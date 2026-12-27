#!/usr/bin/env python
# Portions adapted from Leviathan, commit ecb9f2c (July 21, 2025).
# Copyright 2025 Josh L. Espinoza.
# Licensed under the Apache License, Version 2.0.
#
# Modified by the tethys-nf contributors for Nextflow integration,
# EMBL-EBI pathway scoring, input/integrity validation, and profiling correctness.
# See LICENSE and NOTICE.
import sys,os, argparse, warnings, subprocess, shutil, json
from collections import defaultdict
from pathlib import Path
import pandas as pd
from tqdm import tqdm
import pyfastx

__program__ = os.path.split(sys.argv[0])[-1]

from pyexeggutor import (
    open_file_reader,
    open_file_writer,
    write_json,
    build_logger,
    format_bytes,
    get_directory_tree,
    get_directory_size,
    get_md5hash_from_directory,
)
from tethys.utils import (
    read_annotations,
)


def main(args=None):
    python_executable = sys.executable
    script_directory  =  os.path.dirname(os.path.abspath( __file__ ))
    script_filename = __program__
    description = """
    Running: {} v{} via Python v{} | {}""".format(__program__, sys.version.split(" ")[0], python_executable, script_filename)
    usage = f"{__program__} -i/--input path/to/input.tsv -a path/to/annotations.tsv -o/--output_directory path/to/output_directory/"
    epilog = "Tethys"

    parser = argparse.ArgumentParser(description=description, usage=usage, epilog=epilog, formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument("-i","--input", type=str, default="stdin", help = "path/to/input.tsv[.gz] [id_genome, path/to/assembly.fasta, path/to/cds.fasta. [Optional: id_genome_cluster]] (No header, Tab delimited)")
    parser.add_argument("-a","--annotations", type=str, help = "path/to/annotations.tsv[.gz] from either PyKOfamSearch or PyHMMSearch (with header). Note: Assumes protein-level annotations have same protein identifiers as CDS sequences")
    parser.add_argument("-f","--annotation_format", type=str, default="pykofamsearch",
                       choices={"pykofamsearch", "pyhmmsearch", "pykofamsearch-reformatted", "pyhmmsearch-reformatted", "custom"},
                       help = "Annotation format. [Default: pykofamsearch]")
    parser.add_argument("-o","--output_directory", type=str, help = "path/to/output_directory/ output directory that includes feature_mapping.tsv, genomes.tsv, and cds.fasta")
    parser.add_argument("--annotation_metadata", type=str, default=None, help="Optional annotation_metadata.json to validate and stage into output_directory before MD5 hashing")
    parser.add_argument("--strict_annotations", action="store_true", help="Fail if any gene in --annotations does not match a CDS sequence in --input")
    parser.add_argument("--index_all_cds", action="store_true", help="Index all predicted CDSs (including unannotated CDSs with empty feature set) in cds.fasta.gz and feature_mapping.tsv.gz")

    opts = parser.parse_args()
    opts.script_directory  = script_directory
    opts.script_filename = script_filename

    logger = build_logger("tethys preprocess")
    logger.info(f"Command: {sys.argv}")

    logger.info(f"Creating output directory: {opts.output_directory}")
    os.makedirs(opts.output_directory, exist_ok=True)

    logger.info(f"Reading input: {opts.input}")
    if opts.input == "stdin":
        opts.input = sys.stdin

    df_input = pd.read_csv(opts.input, sep="\t", header=None, dtype=str, keep_default_na=False)
    number_of_genomes, m = df_input.shape
    if m not in {3,4}:
        raise IndexError("--input must have 3 or 4 tab-delimited columns")
    df_input.columns = ["id_genome", "assembly", "cds", "id_genome_cluster"][:m]

    seen_genomes = set()
    seen_basenames = set()
    for id_genome, asm_path in zip(df_input["id_genome"], df_input["assembly"]):
        if not id_genome or id_genome in {".", ".."} or any(ch in id_genome for ch in ("/", "\\", "\x00")):
            raise ValueError(f"Unsafe or empty id_genome in --input: {id_genome!r}")
        if id_genome in seen_genomes:
            raise ValueError(f"Duplicate id_genome in --input: {id_genome!r}")
        seen_genomes.add(id_genome)
        asm_name = Path(asm_path).name
        if asm_name in seen_basenames:
            raise ValueError(f"Duplicate assembly filename in --input: {asm_name!r}")
        seen_basenames.add(asm_name)

    df_input = df_input.set_index("id_genome")
    
    genome_to_genomecluster = None
    if "id_genome_cluster" in df_input.columns:
        genome_to_genomecluster = df_input["id_genome_cluster"].to_dict()

    logger.info(f"Reading annotations: {opts.annotations} [Format: {opts.annotation_format}]")
    gene_to_features = read_annotations(opts.annotations, format=opts.annotation_format)

    cds_identifiers = set()
    cds_order = []
    annotated_cds_count = 0
    unannotated_cds_count = 0
    gene_to_genome = dict()
    seen_all_genes = dict()
    with open_file_writer(os.path.join(opts.output_directory, "cds.fasta.gz")) as f:
        for id_genome, cds_filepath in tqdm(df_input["cds"].items(), total=number_of_genomes, desc="Extract feature sequences from CDS fasta"):
            if os.path.getsize(cds_filepath) == 0:
                logger.warning(f"Skipping 0-byte CDS FASTA for genome '{id_genome}': {cds_filepath}")
                continue
            for id_gene, seq in pyfastx.Fasta(cds_filepath, build_index=False):
                if id_gene in seen_all_genes:
                    prev_genome = seen_all_genes[id_gene]
                    if prev_genome == id_genome:
                        raise ValueError(f"Duplicate CDS gene ID '{id_gene}' within genome '{id_genome}'")
                    raise ValueError(
                        f"Duplicate CDS gene ID '{id_gene}' across genomes '{prev_genome}' and '{id_genome}'"
                    )
                seen_all_genes[id_gene] = id_genome
                has_features = bool(gene_to_features.get(id_gene))
                if has_features or opts.index_all_cds:
                    feature_set = gene_to_features[id_gene] if has_features else set()
                    print(">%s [id_genome=%s][features=%s]\n%s" % (id_gene, id_genome, feature_set, seq), file=f)
                    cds_identifiers.add(id_gene)
                    cds_order.append(id_gene)
                    gene_to_genome[id_gene] = id_genome
                    if has_features:
                        annotated_cds_count += 1
                    else:
                        unannotated_cds_count += 1

    genes_missing_cds_sequences = set(gene_to_features.keys()) - cds_identifiers
    if genes_missing_cds_sequences:
        logger.warning(f"Number of genes in --annotations that do not have sequences from --input: {len(genes_missing_cds_sequences)}")
        with open_file_writer(os.path.join(opts.output_directory, "genes_missing_cds_sequences.list")) as f:
            for id_gene in sorted(genes_missing_cds_sequences):
                print(id_gene, file=f)
        if opts.strict_annotations:
            sample = ", ".join(sorted(genes_missing_cds_sequences)[:10])
            raise ValueError(
                f"--strict_annotations rejected {len(genes_missing_cds_sequences)} orphan gene IDs "
                f"in --annotations missing from CDS sequences (e.g. {sample})"
            )

    if not cds_identifiers:
        if opts.index_all_cds:
            raise IndexError("None of the input genomes contained any CDS sequences")
        raise IndexError("None of the CDS identifiers had protein representatives in --annotations")

    if opts.index_all_cds:
        logger.info(
            f"Number of CDS sequences indexed (--index_all_cds): {len(cds_identifiers)} "
            f"(annotated={annotated_cds_count}, unannotated={unannotated_cds_count})"
        )
    else:
        logger.info(f"Number of CDS sequences with features: {len(cds_identifiers)}")

    feature_mapping_filepath = os.path.join(opts.output_directory, "feature_mapping.tsv.gz")
    logger.info(f"Building feature mappings: {feature_mapping_filepath}")

    f_feature_mapping = open_file_writer(feature_mapping_filepath)
    genomes_with_features = set()
    genes_to_write = cds_order if opts.index_all_cds else [g for g in gene_to_features.keys() if g in cds_identifiers]
    if genome_to_genomecluster:
        for id_gene in tqdm(genes_to_write, desc="Writing feature mapping table [Genome_Clusters = True]"):
            feature_val = gene_to_features[id_gene] if id_gene in gene_to_features else []
            id_genome = gene_to_genome[id_gene]
            id_genome_cluster = genome_to_genomecluster[id_genome]
            fields = [id_gene, feature_val, id_genome, id_genome_cluster]
            print(*fields, sep="\t", file=f_feature_mapping)
            genomes_with_features.add(id_genome)
    else:
        for id_gene in tqdm(genes_to_write, desc="Writing feature mapping table [Genome_Clusters = False]"):
            feature_val = gene_to_features[id_gene] if id_gene in gene_to_features else []
            id_genome = gene_to_genome[id_gene]
            fields = [id_gene, feature_val, id_genome]
            print(*fields, sep="\t", file=f_feature_mapping)
            genomes_with_features.add(id_genome)

    f_feature_mapping.close()

    genomes_with_filepaths = set(df_input.index)
    genomes_without_features = genomes_with_filepaths - genomes_with_features
    n_genomes_without_features = len(genomes_without_features)
    if genomes_without_features:
        logger.info(f"Including {df_input.shape[0] - n_genomes_without_features} genomes in index and excluding {n_genomes_without_features} genomes")
        genomes_excluded_filepath = os.path.join(opts.output_directory, "genomes_excluded.list")
        logger.info(f"Writing {n_genomes_without_features} excluded genomes: {genomes_excluded_filepath}")
        with open_file_writer(genomes_excluded_filepath) as f:
            for id in genomes_without_features:
                print(id, file=f)
    else:
        logger.info(f"Including all {df_input.shape[0]} genomes in index")

    genomes_filepath = os.path.join(opts.output_directory, "genomes.tsv.gz")
    logger.info(f"Writing genome filepaths: {genomes_filepath}")
    df_input = df_input.drop(list(genomes_without_features))
    df_input["assembly"].to_csv(genomes_filepath, sep="\t", header=None)

    cds_indexing_mode = "all_cds" if opts.index_all_cds else "annotated_only"
    preprocess_meta = {
        "cds_indexing_mode": cds_indexing_mode,
        "number_of_genes": len(cds_identifiers),
        "number_of_annotated_genes": annotated_cds_count,
        "number_of_unannotated_genes": unannotated_cds_count,
    }
    preprocess_meta_dst = os.path.join(opts.output_directory, "preprocess_metadata.json")
    logger.info(f"Writing preprocessing provenance metadata: {preprocess_meta_dst}")
    write_json(preprocess_meta, preprocess_meta_dst)

    if opts.annotation_metadata:
        with open(opts.annotation_metadata, "r", encoding="utf-8") as mf:
            parsed_meta = json.load(mf)
        if not isinstance(parsed_meta, dict):
            raise ValueError("--annotation_metadata must contain a JSON object")
        parsed_meta["cds_indexing_mode"] = cds_indexing_mode
        meta_dst = os.path.join(opts.output_directory, "annotation_metadata.json")
        logger.info(f"Writing annotation provenance metadata: {meta_dst}")
        write_json(parsed_meta, meta_dst)

    md5hash_filepath = os.path.join(opts.output_directory, "md5hashes.json")
    logger.info(f"Calculating md5 hashes: {md5hash_filepath}")
    file_to_hash = get_md5hash_from_directory(opts.output_directory)
    write_json(file_to_hash, md5hash_filepath)

    logger.info(f"Completed preprocessing input data for tethys index: {opts.output_directory}")
    logger.info(f"Directory size of tethys preprocessing: {format_bytes(get_directory_size(opts.output_directory))}")
    logger.info(f"Directory structure of tethys preprocessing:\n{get_directory_tree(opts.output_directory, ascii=True)}")
    logger.info(f"Completed running tethys-preprocess: {opts.output_directory}")

if __name__ == "__main__":
    main()
