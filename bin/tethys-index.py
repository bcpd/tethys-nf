#!/usr/bin/env python
# Portions adapted from Leviathan, commit ecb9f2c (July 21, 2025).
# Copyright 2025 Josh L. Espinoza.
# Licensed under the Apache License, Version 2.0.
#
# Modified by the tethys-nf contributors for Nextflow integration,
# EMBL-EBI pathway scoring, input/integrity validation, and profiling correctness.
# See LICENSE and NOTICE.
import sys,os, argparse, warnings, subprocess, shutil, tempfile
from collections import defaultdict
from tqdm import tqdm

__program__ = os.path.split(sys.argv[0])[-1]

from pyexeggutor import (
    open_file_reader,
    open_file_writer,
    read_pickle, 
    write_pickle,
    read_json,
    write_json,
    build_logger,
    reset_logger,
    format_duration,
    format_header,
    format_bytes,
    get_timestamp,
    get_directory_tree,
    get_directory_size,
    RunShellCommand,
)

from tethys.index import(
    build_index_md5_manifest,
    md5_file,
    process_genomic_databases_and_check_inputs,
    publish_staged_files_with_rollback,
    required_index_artifacts,
    update_genome_database_with_fasta_filepaths_and_check_inputs,
    load_pathway_database_and_check_inputs,
    check_salmon_index,
    run_salmon_indexer,
    run_sylph_genomes_sketcher,
    sha256_file,
    verify_file_sha256,
    verify_index_integrity,
)
from tethys.pathway_ebi import (
    EBI_ENGINE_NAME,
    MODULES_TABLE_FILENAME,
    get_ebi_engine_version,
    resolve_modules_table_path,
    validate_modules_table,
)

def main(args=None):
    python_executable = sys.executable
    bin_directory = os.path.dirname(python_executable)
    script_directory  =  os.path.dirname(os.path.abspath( __file__ ))
    script_filename = __program__
    description = """
    Running: {} v{} via Python v{} | {}""".format(__program__, sys.version.split(" ")[0], python_executable, script_filename)
    usage = f"{__program__} --fasta path/to/cds.fasta --feature_mapping path/to/features.tsv --genomes path/to/genomes.tsv  --index_directory path/to/tethys_index/"
    epilog = "Tethys"

    parser = argparse.ArgumentParser(description=description, usage=usage, epilog=epilog, formatter_class=argparse.RawTextHelpFormatter)

    parser_io = parser.add_argument_group('I/O arguments')
    parser_io.add_argument("-f","--fasta", type=str,  help = "path/to/cds.fasta")
    parser_io.add_argument("-m","--feature_mapping", type=str,  help = "path/to/feature_mapping.tsv [id_gene, feature_set, id_genome, (Optional: id_genome_cluster)] (No header)")
    parser_io.add_argument("-g","--genomes", type=str, help = "path/to/genomes.tsv [id_genome, path/to/genome] (No header)")
    parser_io.add_argument("-d","--index_directory", type=str, required=True, help = "path/to/index_directory/")
    parser_io.add_argument("-u", "--update_with_genomes", action="store_true",  help = "Update databases with genomes for Sylph sketches")
    parser_io.add_argument("--index_manifest_sha256", type=str, default=None, help="Optional expected 64-hex SHA-256 digest of existing index/md5hashes.json verified before --update_with_genomes")
    parser_io.add_argument("--allow_unverified_legacy_index", action="store_true", help="Explicitly allow updating a legacy manifest-free index without md5hashes.json verification (incompatible with --index_manifest_sha256)")
    parser_io.add_argument("--annotation_metadata", type=str, default=None, help = "Optional annotation_metadata.json whose provenance keys are recorded in config.json")
    parser_io.add_argument("--cds_indexing_mode", type=str, choices=("all_cds", "annotated_only"), default=None, help="Optional explicit CDS indexing mode provenance ('all_cds' or 'annotated_only'); auto-loaded from sibling preprocess_metadata.json or --annotation_metadata when omitted")

    parser_utility = parser.add_argument_group('Utility arguments')
    parser_utility.add_argument("-p","--n_jobs", type=int, default=1,  help = "Number of threads to use.  Use -1 for all available. [Default: 1]")
    parser_utility.add_argument("--no_check", action="store_true",  help = "Don't check to ensure --genomes set equals --feature_mapping genome set")

    parser_salmon_index = parser.add_argument_group('salmon index arguments')
    parser_salmon_index.add_argument("--salmon_executable", type=str, help="salmon executable [Default: $PATH]")
    parser_salmon_index.add_argument("--salmon_index_options", type=str, default="", help="salmon index | More options (e.g. --arg=1 ) https://salmon.readthedocs.io/en/latest/ [Default: '']")

    parser_sylph_sketch = parser.add_argument_group('Sylph genomes sketcher arguments (Fastq)')
    parser_sylph_sketch.add_argument("--sylph_executable", type=str, help="Sylph executable [Default: $PATH]")
    parser_sylph_sketch.add_argument("--sylph_k", type=int, choices={21,31}, default=31,  help="Sylph |  Value of k. Only k = 21, 31 are currently supported. [Default: 31]")
    parser_sylph_sketch.add_argument("--sylph_minimum_spacing", type=int,  default=30,  help="Sylph |  Minimum spacing between selected k-mers on the genomes [Default: 30]")
    parser_sylph_sketch.add_argument("--sylph_subsampling_rate", type=int, default=200,  help="Sylph | Subsampling rate.\t[Default: 200]")
    parser_sylph_sketch.add_argument("--sylph_sketch_options", type=str, default="", help="Sylph | More options for `sylph sketch` (e.g. --arg=1 ) [Default: '']")

    parser_pathways = parser.add_argument_group('Pathway database arguments')
    parser_pathways.add_argument("--pathway_database", type=str, default=None, help="EMBL-EBI plain-text modules_table.tsv (or directory containing it), or 'packaged' to use kegg-pathways-completeness's bundled definitions.")
    parser_pathways.add_argument("--pathway_database_sha256", type=str, default=None, help="Optional expected 64-hex SHA-256 digest of --pathway_database verified before indexing")

    opts = parser.parse_args()
    opts.script_directory  = script_directory
    opts.script_filename = script_filename

    logger = build_logger("tethys index")
    logger.info(f"Command: {sys.argv}")

    if opts.allow_unverified_legacy_index and opts.index_manifest_sha256:
        parser.error("--allow_unverified_legacy_index cannot be combined with --index_manifest_sha256")

    if opts.update_with_genomes:
        if not opts.genomes:
            parser.error("--genomes is required when --update_with_genomes is specified")
        check_salmon_index(os.path.join(opts.index_directory, "salmon_index"), logger=logger)
    else:
        if not opts.fasta or not opts.feature_mapping:
            parser.error("--fasta and --feature_mapping are required when --update_with_genomes is not specified")
        if not opts.no_check and opts.genomes:
            genomes_with_filepaths = set()
            with open_file_reader(opts.genomes) as f:
                for line in f:
                    line = line.strip()
                    if line:
                        id_genome, filepath = line.split("\t")
                        genomes_with_filepaths.add(id_genome)

            genomes_with_features = set()
            with open_file_reader(opts.feature_mapping) as f:
                for line in f:
                    line = line.strip()
                    if line:
                        fields = line.split("\t")
                        id_genome = fields[2]
                        genomes_with_features.add(id_genome)
            if genomes_with_filepaths == genomes_with_features:
                logger.info("All genomes in --genomes are in --feature_mapping")
            else:
                msg = f"{len(genomes_with_filepaths) - len(genomes_with_features)} genomes in --genomes are missing from --feature_mapping"
                logger.critical(msg)
                parser.error(msg)
    
    if opts.n_jobs == -1:
        from multiprocessing import cpu_count 
        opts.n_jobs = cpu_count()
        logger.info(f"Setting --n_jobs to maximum threads {opts.n_jobs}")

    assert opts.n_jobs >= 1

    if not opts.salmon_executable:
        salmon_in_path = shutil.which("salmon")
        opts.salmon_executable = salmon_in_path or os.path.join(bin_directory, "salmon")
    if not os.path.exists(opts.salmon_executable):
        raise FileNotFoundError(f"salmon executable doesn't exist: {opts.salmon_executable}")

    if not opts.sylph_executable:
        sylph_in_path = shutil.which("sylph")
        opts.sylph_executable = sylph_in_path or os.path.join(bin_directory, "sylph")
    if not os.path.exists(opts.sylph_executable):
        raise FileNotFoundError(f"sylph executable doesn't exist: {opts.sylph_executable}")

    resolved_pathway_tsv = None
    pathway_db_source = None
    pathway_db_sha256 = None
    if not opts.update_with_genomes:
        if not opts.pathway_database:
            raise ValueError(
                "Missing --pathway_database: supply a local EBI plain-text modules_table.tsv "
                "(or directory containing it), or pass '--pathway_database packaged'."
            )
        resolved_pathway_tsv, pathway_db_source = resolve_modules_table_path(opts.pathway_database)
        if opts.pathway_database_sha256:
            pathway_db_sha256 = verify_file_sha256(
                resolved_pathway_tsv,
                opts.pathway_database_sha256,
                label="pathway_database",
            )
        else:
            pathway_db_sha256 = sha256_file(resolved_pathway_tsv)
        validate_modules_table(resolved_pathway_tsv)
        logger.info(
            f"Using {EBI_ENGINE_NAME} ({get_ebi_engine_version()}) modules table "
            f"[{pathway_db_source}]: {resolved_pathway_tsv} (sha256={pathway_db_sha256})"
        )

    if all([os.path.exists(opts.index_directory), not opts.update_with_genomes]):
        raise FileExistsError(f"--index_directory {opts.index_directory} already exists. Use --update_with_genomes or remove it")

    os.makedirs(os.path.join(opts.index_directory, "database"), exist_ok=True)
    os.makedirs(os.path.join(opts.index_directory, "logs"), exist_ok=True)
    os.makedirs(os.path.join(opts.index_directory, "tmp"), exist_ok=True)

    if not opts.update_with_genomes:
        logger.info("Processing and checking input files")
        config = dict(
            fasta_filepath=opts.fasta,
            feature_mapping_filepath=opts.feature_mapping,
            contains_genome_cluster_mapping=False,
            contains_genome_filepaths=False,
            timestamp=get_timestamp(),
        )

        config, gene_to_data, genome_to_data = process_genomic_databases_and_check_inputs(
            fasta=opts.fasta, 
            feature_mapping=opts.feature_mapping, 
            genomes=opts.genomes,
            logger=logger,
            config=config,
        )

        config["contains_pathways"] = False
        if resolved_pathway_tsv is not None:
            logger.info("Copying plain-text EBI pathway modules table to index")
            shutil.copy(
                str(resolved_pathway_tsv),
                os.path.join(opts.index_directory, "database", MODULES_TABLE_FILENAME),
                follow_symlinks=True,
            )
            config["contains_pathways"] = True
            config["pathway_db_source"] = pathway_db_source
            config["pathway_db_sha256"] = pathway_db_sha256

        if config["contains_pathways"]:
            config, _module_to_kos = load_pathway_database_and_check_inputs(
                index_directory=opts.index_directory, 
                gene_to_data=gene_to_data, 
                logger=logger, 
                config=config,
            )

        valid_cds_modes = {"all_cds", "annotated_only"}
        explicit_cds_mode = opts.cds_indexing_mode

        sibling_preprocess_meta = os.path.join(
            os.path.dirname(os.path.abspath(opts.feature_mapping)),
            "preprocess_metadata.json",
        )
        if os.path.isfile(sibling_preprocess_meta):
            logger.info(f"Reading preprocessing provenance from: {sibling_preprocess_meta}")
            prep_meta = read_json(sibling_preprocess_meta)
            if not isinstance(prep_meta, dict):
                raise ValueError(f"{sibling_preprocess_meta} must contain a JSON object")
            if "cds_indexing_mode" in prep_meta:
                prep_mode = prep_meta["cds_indexing_mode"]
                if not isinstance(prep_mode, str) or prep_mode not in valid_cds_modes:
                    raise ValueError(
                        f"Invalid cds_indexing_mode in {sibling_preprocess_meta}: {prep_mode!r}; "
                        f"expected one of {sorted(valid_cds_modes)}"
                    )
                if explicit_cds_mode is not None and explicit_cds_mode != prep_mode:
                    raise ValueError(
                        f"Conflicting cds_indexing_mode between --cds_indexing_mode ({explicit_cds_mode!r}) "
                        f"and {sibling_preprocess_meta} ({prep_mode!r})"
                    )
                explicit_cds_mode = prep_mode

        if opts.annotation_metadata:
            logger.info(f"Recording annotation provenance from: {opts.annotation_metadata}")
            annotation_meta = read_json(opts.annotation_metadata)
            if not isinstance(annotation_meta, dict):
                raise ValueError("--annotation_metadata must contain a JSON object")
            for key in ("annotation_backend", "annotation_provenance", "gtdb_prefilter"):
                if key in annotation_meta:
                    config[key] = annotation_meta[key]
            if "cds_indexing_mode" in annotation_meta:
                ann_mode = annotation_meta["cds_indexing_mode"]
                if not isinstance(ann_mode, str) or ann_mode not in valid_cds_modes:
                    raise ValueError(
                        f"Invalid cds_indexing_mode in --annotation_metadata: {ann_mode!r}; "
                        f"expected one of {sorted(valid_cds_modes)}"
                    )
                if explicit_cds_mode is not None and explicit_cds_mode != ann_mode:
                    raise ValueError(
                        f"Conflicting cds_indexing_mode between preprocessing/CLI ({explicit_cds_mode!r}) "
                        f"and --annotation_metadata ({ann_mode!r})"
                    )
                explicit_cds_mode = ann_mode

        if explicit_cds_mode is not None:
            if explicit_cds_mode == "annotated_only" and config.get("number_of_unannotated_genes", 0) > 0:
                raise ValueError(
                    f"Contradictory cds_indexing_mode='annotated_only': feature mapping contains "
                    f"{config['number_of_unannotated_genes']} unannotated CDS(s)"
                )
            config["cds_indexing_mode"] = explicit_cds_mode

        logger.info("Writing config and database files")
        write_json(config, os.path.join(opts.index_directory,  "config.json"))
        write_pickle(gene_to_data, os.path.join(opts.index_directory, "database", "gene_to_data.pkl.gz"))
        write_pickle(genome_to_data, os.path.join(opts.index_directory, "database", "genome_to_data.pkl.gz"))

        cmd_salmon_indexer = run_salmon_indexer(
            logger=logger,
            log_directory = os.path.join(opts.index_directory, "logs"),
            salmon_executable=opts.salmon_executable,
            n_jobs=opts.n_jobs,
            fasta=opts.fasta,
            index_directory=opts.index_directory,
            index_options=opts.salmon_index_options,
        )
    else:
        verify_index_integrity(
            opts.index_directory,
            ["config.json"],
            expected_manifest_sha256=opts.index_manifest_sha256,
            allow_unverified_legacy=bool(opts.allow_unverified_legacy_index),
        )
        config_filepath = os.path.join(opts.index_directory, "config.json")
        logger.info(f"Loading config: {config_filepath}")
        config = read_json(config_filepath)
        verify_index_integrity(
            opts.index_directory,
            required_index_artifacts(opts.index_directory, mode="update_with_genomes", config=config),
            expected_manifest_sha256=opts.index_manifest_sha256,
            allow_unverified_legacy=bool(opts.allow_unverified_legacy_index),
            verify_salmon_tree=True,
        )

        logger.info("Updating genome database with filepaths")
        config, gene_to_data, genome_to_data = update_genome_database_with_fasta_filepaths_and_check_inputs(
            index_directory=opts.index_directory, 
            genomes=opts.genomes,
            logger=logger,
            config=config,
            enforce_genome_match=not opts.no_check,
        )

        # Stage Sylph sketch, updated metadata, replacement manifest, and logs before replacing live index files
        stage_dir = tempfile.mkdtemp(prefix=".tethys_update_", dir=opts.index_directory)
        try:
            os.makedirs(os.path.join(stage_dir, "database"), exist_ok=True)
            os.makedirs(os.path.join(stage_dir, "logs"), exist_ok=True)
            os.makedirs(os.path.join(stage_dir, "tmp"), exist_ok=True)
            genome_filepaths = os.path.join(stage_dir, "tmp", "genome_filepaths.list")
            with open_file_writer(genome_filepaths) as f:
                for id_genome, data in tqdm(genome_to_data.items(), f"Writing filepaths: {genome_filepaths}"):
                    print(data["filepath"], file=f)
            logger.info("Running Sylph genome sketcher (staged update)")
            run_sylph_genomes_sketcher(
                logger=logger,
                log_directory=os.path.join(stage_dir, "logs"),
                sylph_executable=opts.sylph_executable,
                n_jobs=opts.n_jobs,
                genome_filepaths=genome_filepaths,
                index_directory=stage_dir,
                k=opts.sylph_k,
                minimum_spacing=opts.sylph_minimum_spacing,
                subsampling_rate=opts.sylph_subsampling_rate,
                sylph_sketch_options=opts.sylph_sketch_options,
            )
            staged_syldb = os.path.join(stage_dir, "database", "genomes.syldb")
            if not os.path.isfile(staged_syldb) or os.path.getsize(staged_syldb) == 0:
                raise FileNotFoundError(f"Staged Sylph sketch missing or empty: {staged_syldb}")
            staged_cfg = os.path.join(stage_dir, "config.json")
            staged_genome_pkl = os.path.join(stage_dir, "database", "genome_to_data.pkl.gz")
            write_json(config, staged_cfg)
            write_pickle(genome_to_data, staged_genome_pkl)

            staged_manifest = build_index_md5_manifest(opts.index_directory)
            staged_manifest["config.json"] = md5_file(staged_cfg)
            staged_manifest["database/genomes.syldb"] = md5_file(staged_syldb)
            staged_manifest["database/genome_to_data.pkl.gz"] = md5_file(staged_genome_pkl)
            staged_manifest = dict(sorted(staged_manifest.items()))
            staged_md5_path = os.path.join(stage_dir, "md5hashes.json")
            write_json(staged_manifest, staged_md5_path)

            publish_relpaths = [
                "database/genomes.syldb",
                "database/genome_to_data.pkl.gz",
                "config.json",
                "md5hashes.json",
                "tmp/genome_filepaths.list",
            ]
            staged_logs_dir = os.path.join(stage_dir, "logs")
            for log_name in sorted(os.listdir(staged_logs_dir)):
                if os.path.isfile(os.path.join(staged_logs_dir, log_name)):
                    publish_relpaths.append(f"logs/{log_name}")

            publish_staged_files_with_rollback(
                opts.index_directory,
                stage_dir,
                publish_relpaths,
            )
        finally:
            shutil.rmtree(stage_dir, ignore_errors=True)

    if (not opts.update_with_genomes) and config.get("contains_genome_filepaths", False):
        logger.info("Writing genome filepaths for Sylph")
        genome_filepaths = os.path.join(opts.index_directory, "tmp", "genome_filepaths.list")
        with open_file_writer(genome_filepaths) as f:
            for id_genome, data in tqdm(genome_to_data.items(), f"Writing filepaths: {genome_filepaths}"):
                print(data["filepath"], file=f)
        logger.info("Running Sylph genome sketcher")
        cmd_sylph_genomes_sketcher = run_sylph_genomes_sketcher(
            logger=logger,
            log_directory = os.path.join(opts.index_directory, "logs"),
            sylph_executable=opts.sylph_executable, 
            n_jobs=opts.n_jobs, 
            genome_filepaths=genome_filepaths, 
            index_directory=opts.index_directory,
            k=opts.sylph_k, 
            minimum_spacing=opts.sylph_minimum_spacing, 
            subsampling_rate=opts.sylph_subsampling_rate, 
            sylph_sketch_options=opts.sylph_sketch_options,
        )
    elif not opts.update_with_genomes:
        logger.warning("--genomes not provided so the catalog builder is not building Sylph sketches")

    if not opts.update_with_genomes:
        md5hash_filepath = os.path.join(opts.index_directory, "md5hashes.json")
        logger.info(f"Calculating canonical index-relative md5 hashes: {md5hash_filepath}")
        file_to_hash = build_index_md5_manifest(opts.index_directory)
        fd, tmp_md5 = tempfile.mkstemp(prefix=".md5hashes_", suffix=".json", dir=opts.index_directory)
        os.close(fd)
        try:
            write_json(file_to_hash, tmp_md5)
            os.replace(tmp_md5, md5hash_filepath)
        finally:
            if os.path.exists(tmp_md5):
                os.unlink(tmp_md5)

    logger.info(f"Completed building tethys index: {opts.index_directory}")
    logger.info(f"Directory size of tethys index: {format_bytes(get_directory_size(opts.index_directory))}")
    logger.info(f"Directory structure of tethys index:\n{get_directory_tree(opts.index_directory, ascii=True)}")
    logger.info(f"Completed running tethys-index: {opts.index_directory}")

if __name__ == "__main__":
    main()
