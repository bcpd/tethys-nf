#!/usr/bin/env python
# Portions adapted from Leviathan, commit ecb9f2c (July 21, 2025).
# Copyright 2025 Josh L. Espinoza.
# Licensed under the Apache License, Version 2.0.
#
# Modified by the tethys-nf contributors for Nextflow integration,
# EMBL-EBI pathway scoring, input/integrity validation, and profiling correctness.
# See LICENSE and NOTICE.
import sys,os, argparse, warnings, subprocess, glob, shutil, logging
from collections import defaultdict
import pandas as pd
import xarray as xr
from tqdm import tqdm
from pathlib import Path

__program__ = os.path.split(sys.argv[0])[-1]

from pyexeggutor import (
    read_pickle, 
    read_json,
    build_logger,
    get_file_size,
    format_bytes,
    RunShellCommand,
)

from tethys.index import (
    required_index_artifacts,
    verify_index_integrity,
    write_sample_provenance,
)
from tethys.profile_taxonomy import(
    check_genome_database,
    check_reads_format,
    run_sylph_reads_sketcher,
    run_sylph_profiler,
)

def main(args=None):
    python_executable = sys.executable
    bin_directory = os.path.dirname(python_executable)
    script_directory  =  os.path.dirname(os.path.abspath( __file__ ))
    script_filename = __program__
    description = """
    Running: {} v{} via Python v{} | {}""".format(__program__, sys.version.split(" ")[0], python_executable, script_filename)
    usage = f"{__program__} -1 forward.fq[.gz] -2 reverse.fq[.gz] -n sample_name -o project_directory --index_directory path/to/tethys_index/"
    epilog = "Tethys"

    parser = argparse.ArgumentParser(description=description, usage=usage, epilog=epilog, formatter_class=argparse.RawTextHelpFormatter)

    parser_io = parser.add_argument_group('I/O arguments')
    parser_io.add_argument("-1","--forward_reads", type=str,  help = "path/to/forward_reads.fq[.gz] (Cannot be used with -s/--read_sketch)")
    parser_io.add_argument("-2","--reverse_reads", type=str,  help = "path/to/reverse_reads.fq[.gz] (Cannot be used with -s/--read_sketch)")
    parser_io.add_argument("-s","--reads_sketch", type=str, help = "path/to/reads_sketch.sylsp (Cannot be used with -1/-2)")
    parser_io.add_argument("-n", "--name", type=str, required=True, help="Name of sample")
    parser_io.add_argument("-o","--project_directory", type=str, default="tethys_output/profiling/taxonomy", help = "path/to/project_directory")
    parser_io.add_argument("-d","--index_directory", type=str, required=True, help = "path/to/index_directory/")
    parser_io.add_argument("--index_manifest_sha256", type=str, default=None, help="Optional expected 64-hex SHA-256 digest of index/md5hashes.json verified before loading pickles")
    parser_io.add_argument("--allow_unverified_legacy_index", action="store_true", help="Explicitly allow profiling a legacy manifest-free index without md5hashes.json verification (incompatible with --index_manifest_sha256 and --write_provenance)")
    parser_io.add_argument("--write_provenance", action="store_true", help="Write run_provenance.json into sample output directory for cross-run merge verification")
    parser_io.add_argument("-f","--output_format", type=str, choices={"tsv", "parquet"}, default="parquet", help = "Output format [Default: parquet]")

    parser_utility = parser.add_argument_group('Utility arguments')
    parser_utility.add_argument("-p","--n_jobs", type=int, default=1,  help = "Number of threads to use.  Use -1 for all available. [Default: 1]")
    parser_utility.add_argument("--log_level", default="INFO", choices=["CRITICAL","ERROR","WARNING","INFO","DEBUG"], help="Logging verbosity")
    parser_utility.add_argument("--log_file", help="Optional log destination")

    parser_sylph_sketch = parser.add_argument_group('Sylph reads sketcher arguments (Fastq)')
    parser_sylph_sketch.add_argument("--sylph_executable", type=str, help="Sylph executable [Default: $PATH]")
    parser_sylph_sketch.add_argument("--sylph_k", type=int, choices={21,31}, default=31,  help="Sylph | k (21 or 31). [Default: 31]")
    parser_sylph_sketch.add_argument("--sylph_minimum_spacing", type=int,  default=30,  help="Sylph | Minimum spacing between selected k-mers [Default: 30]")
    parser_sylph_sketch.add_argument("--sylph_subsampling_rate", type=int, default=200,  help="Sylph | Subsampling rate. [Default: 200]")
    parser_sylph_sketch.add_argument("--sylph_sketch_options", type=str, default="", help="Sylph | More options for `sylph sketch` [Default: '']")

    parser_sylph_profile = parser.add_argument_group('Sylph profile arguments')
    parser_sylph_profile.add_argument("--sylph_profile_minimum_ani", type=float, default=95, help="Sylph profile | Minimum adjusted ANI [Default: 95]")
    parser_sylph_profile.add_argument("--sylph_profile_minimum_number_kmers", type=int, default=50, help="Sylph profile | Min number of sampled k-mers [Default: 50]")
    parser_sylph_profile.add_argument("--sylph_profile_minimum_count_correct", type=int, default=3, help="Sylph profile | Min k-mer multiplicity for correction [Default: 3]")
    parser_sylph_profile.add_argument("--sylph_profile_options", type=str, default="", help="Sylph profile | More options for `sylph profile` [Default: '']")

    opts = parser.parse_args()
    opts.script_directory  = script_directory
    opts.script_filename = script_filename

    logger = build_logger("tethys profile-taxonomy")
    log_level = getattr(logging, opts.log_level.upper(), logging.INFO)
    logger.setLevel(log_level)
    if opts.log_file:
        fh = logging.FileHandler(opts.log_file)
        fh.setLevel(log_level)
        logger.addHandler(fh)
    logger.info(f"Command: {sys.argv}")

    def _require_file(path_str: str, label: str) -> None:
        if not path_str:
            return
        if not os.path.exists(path_str):
            parser.error(f"{label} not found: {path_str}")
        if path_str.endswith('.gz'):
            with open(path_str, 'rb') as fh:
                magic = fh.read(2)
            if magic and magic != b"\x1f\x8b":
                parser.error(f"{label} does not appear to be gzipped despite .gz extension: {path_str}")

    if opts.allow_unverified_legacy_index and opts.index_manifest_sha256:
        parser.error("--allow_unverified_legacy_index cannot be combined with --index_manifest_sha256")
    if opts.allow_unverified_legacy_index and opts.write_provenance:
        parser.error("--allow_unverified_legacy_index cannot be combined with --write_provenance")

    if bool(opts.forward_reads) ^ bool(opts.reverse_reads):
        parser.error("Provide both forward and reverse reads, or a precomputed sketch")

    if opts.forward_reads and opts.reverse_reads:
        _require_file(opts.forward_reads, "Forward reads")
        _require_file(opts.reverse_reads, "Reverse reads")
        left_tag = Path(opts.forward_reads).name
        right_tag = Path(opts.reverse_reads).name
        if left_tag == right_tag:
            parser.error("Forward and reverse reads reference the same file")
        shared_prefix = os.path.commonprefix([left_tag.replace('R1',''), right_tag.replace('R2','')])
        if len(shared_prefix.strip()) < 2:
            logger.warning("Forward/Reverse filenames share little overlap; confirm pairing")

    if opts.reads_sketch:
        _require_file(opts.reads_sketch, "Reads sketch")

    if opts.n_jobs == -1:
        from multiprocessing import cpu_count 
        opts.n_jobs = cpu_count()
        logger.info(f"Setting --n_jobs to maximum threads {opts.n_jobs}")

    assert opts.n_jobs >= 1

    if not opts.sylph_executable:
        sylph_in_path = shutil.which("sylph")
        opts.sylph_executable = sylph_in_path or os.path.join(bin_directory, "sylph")
    if not os.path.exists(opts.sylph_executable):
        raise FileNotFoundError(f"sylph executable not found: {opts.sylph_executable}")

    input_reads_format = check_reads_format(
        forward_reads=opts.forward_reads, 
        reverse_reads=opts.reverse_reads, 
        reads_sketch=opts.reads_sketch,
        logger=logger,
    )

    check_genome_database(
        index_directory=opts.index_directory, 
        logger=logger,
    )
    verify_index_integrity(
        opts.index_directory,
        required_index_artifacts(opts.index_directory, mode="taxonomy"),
        expected_manifest_sha256=opts.index_manifest_sha256,
        allow_unverified_legacy=bool(opts.allow_unverified_legacy_index),
    )
    config = read_json(os.path.join(opts.index_directory, "config.json"))

    output_directory = os.path.join(opts.project_directory, opts.name)
    os.makedirs(output_directory, exist_ok=True)
    os.makedirs(os.path.join(output_directory, "output"), exist_ok=True)
    os.makedirs(os.path.join(output_directory, "intermediate"), exist_ok=True)
    os.makedirs(os.path.join(output_directory, "logs"), exist_ok=True)
    os.makedirs(os.path.join(output_directory, "tmp"), exist_ok=True)

    if input_reads_format == "paired":
        logger.info("Sketching reads")
        cmd_sylph_reads_sketcher = run_sylph_reads_sketcher(
            logger=logger,
            log_directory=os.path.join(output_directory, "logs"), 
            sylph_executable=opts.sylph_executable, 
            n_jobs=opts.n_jobs, 
            output_directory=os.path.join(output_directory, "intermediate"), 
            forward_reads=opts.forward_reads, 
            reverse_reads=opts.reverse_reads,
            k=opts.sylph_k, 
            minimum_spacing=opts.sylph_minimum_spacing, 
            subsampling_rate=opts.sylph_subsampling_rate, 
            sylph_sketch_options=opts.sylph_sketch_options,
        )
        opts.reads_sketch = os.path.join(output_directory, "intermediate", "reads.sylsp")
        logger.info(f"Setting --reads_sketch to {opts.reads_sketch}")
    else:
        logger.info(f"Using provided reads sketch: {opts.reads_sketch}")
        if opts.reads_sketch is None:
            raise ValueError("Provide paired reads or a Sylph sketch")

    logger.info("Running Sylph profiler")
    cmd_sylph_profiler = run_sylph_profiler(
        logger=logger,
        log_directory=os.path.join(output_directory, "logs"), 
        sylph_executable=opts.sylph_executable, 
        n_jobs=opts.n_jobs, 
        output_directory=os.path.join(output_directory, "output"), 
        index_directory=opts.index_directory,
        reads=opts.reads_sketch, 
        minimum_ani=opts.sylph_profile_minimum_ani, 
        minimum_number_kmers=opts.sylph_profile_minimum_number_kmers, 
        minimum_count_correct=opts.sylph_profile_minimum_count_correct, 
        sylph_profile_options=opts.sylph_profile_options, 
    )

    logger.info("Processing genome metadata")
    genomefilepath_to_genomeid = dict()
    genome_to_genomecluster = dict()
    
    genome_to_data = read_pickle(os.path.join(opts.index_directory, "database", "genome_to_data.pkl.gz"))
    for id_genome, data in tqdm(genome_to_data.items(), "Getting filepaths associated with genomes"):
        filepath = data["filepath"] 
        genomefilepath_to_genomeid[filepath] = id_genome
        genome_to_genomecluster[id_genome] = data.get("id_genome_cluster")
    del genome_to_data
       
    sylph_profile_path = os.path.join(output_directory, "output", "sylph_profile.tsv.gz")
    try:
        df_sylph = pd.read_csv(sylph_profile_path, sep="\t", index_col=0)
    except pd.errors.EmptyDataError:
        logger.warning(f"Sylph profile is empty (no header/rows): {sylph_profile_path}")
        df_sylph = pd.DataFrame(columns=["Genome_file", "Taxonomic_abundance", "Sequence_abundance"])

    has_clusters = any(v is not None for v in genome_to_genomecluster.values())

    def _build_abundance_tables(column_name: str):
        if df_sylph.empty:
            df_g = pd.DataFrame(
                {"abundance": pd.Series(dtype=float)},
                index=pd.Index([], name="id_genome", dtype=object),
            )
            df_c = pd.DataFrame(
                {"abundance": pd.Series(dtype=float)},
                index=pd.Index([], name="id_genome_cluster", dtype=object),
            )
            return df_g, df_c
        s_g = df_sylph.reset_index().set_index("Genome_file")[column_name]
        s_g.index = s_g.index.map(lambda filepath: genomefilepath_to_genomeid[filepath])
        s_g.index.name = "id_genome"
        df_g = s_g.to_frame("abundance")
        if has_clusters:
            s_c = df_g["abundance"].groupby(genome_to_genomecluster).sum()
            s_c.index.name = "id_genome_cluster"
            df_c = s_c.to_frame("abundance")
        else:
            df_c = None
        return df_g, df_c

    for metric_prefix, sylph_col, label in (
        ("taxonomic_abundance", "Taxonomic_abundance", "taxonomic abundance"),
        ("sequence_abundance", "Sequence_abundance", "sequence abundance"),
    ):
        genome_abundance_filepath = os.path.join(output_directory, "output", f"{metric_prefix}.genomes.{opts.output_format}")
        if opts.output_format != "parquet":
            genome_abundance_filepath += ".gz"
        logger.info(f"Reformatting {label}: {genome_abundance_filepath}")
        genome_to_abundance, genomecluster_to_abundance = _build_abundance_tables(sylph_col)
        if opts.output_format == "parquet":
            genome_to_abundance.to_parquet(genome_abundance_filepath, index=True)
        else:
            genome_to_abundance.to_csv(genome_abundance_filepath, sep="\t")

        if has_clusters:
            genomecluster_abundance_filepath = os.path.join(output_directory, "output", f"{metric_prefix}.genome_clusters.{opts.output_format}")
            if opts.output_format != "parquet":
                genomecluster_abundance_filepath += ".gz"
            logger.info(f"Aggregating {label} for genome clusters: {genomecluster_abundance_filepath}")
            if opts.output_format == "parquet":
                genomecluster_to_abundance.to_parquet(genomecluster_abundance_filepath, index=True)
            else:
                genomecluster_to_abundance.to_csv(genomecluster_abundance_filepath, sep="\t")

    if opts.write_provenance:
        write_sample_provenance(
            os.path.join(output_directory, "output"),
            opts.index_directory,
            branch="tax",
            detection_policy="legacy_gt_zero",
        )

    logger.info(f"Completed taxonomic profiling: {opts.name}")
    for filepath in glob.glob(os.path.join(output_directory, "output","*")):
        filesize = get_file_size(filepath, format=True)
        logger.info(f"Output: {filepath} ({filesize})")
    logger.info(f"Completed running tethys-profile-taxonomy for {opts.name}: {opts.project_directory}")

if __name__ == "__main__":
    main()
