#!/usr/bin/env python
# Portions adapted from Leviathan, commit ecb9f2c (July 21, 2025).
# Copyright 2025 Josh L. Espinoza.
# Licensed under the Apache License, Version 2.0.
#
# Modified by the tethys-nf contributors for Nextflow integration,
# EMBL-EBI pathway scoring, input/integrity validation, and profiling correctness.
# See LICENSE and NOTICE.
import sys, os, gzip, shutil, subprocess
from pathlib import Path
from collections import defaultdict
from tqdm import tqdm
import pandas as pd
import numpy as np
import xarray as xr
from pyexeggutor import format_bytes, RunShellCommand, check_argument_choice
from tethys.pathway_ebi import (
    CompiledPathwayDatabase,
    build_compiled_module_graphs,
    calculate_ebi_pathway_coverage,
    load_ko_to_modules,
)
from tethys.utils import find_profile_tables

__program__ = os.path.split(sys.argv[0])[-1]


def normalize_profile_sample_id(sample_dir):
    return sample_dir[len("sample="):] if sample_dir.startswith("sample=") else sample_dir


def sample_id_from_profile_filepath(filepath):
    return normalize_profile_sample_id(Path(filepath).parents[1].name)


def add_profile_table(out, filepath, value):
    sample_id = sample_id_from_profile_filepath(filepath)
    if sample_id in out:
        raise ValueError(f"Duplicate normalized sample ID '{sample_id}' while merging {filepath}")
    out[sample_id] = value


def pathway_profile_filename(data_type, level, metric):
    if data_type == "feature_abundances":
        return f"{data_type}.{level}.{metric}.parquet"
    if data_type == "pathway_abundances" and metric == "coverage":
        return f"{data_type}.{level}.coverage.parquet"
    return f"{data_type}.{level}.parquet"


def metric_column(df, data_type, metric):
    if metric in df.columns:
        return metric
    scaled = f"{metric}(scaled)"
    if scaled in df.columns:
        return scaled
    if data_type in {"feature_abundances", "pathway_abundances"}:
        raise KeyError(f"Missing metric column '{metric}' in columns: {list(df.columns)}")
    return metric

def run_salmon_quant(logger, log_directory, salmon_executable, samtools_executable, n_jobs, output_directory, index_directory, forward_reads, reverse_reads, minimum_score_fraction, include_mappings, alignment_format, salmon_gzip, salmon_quant_options):
    quant_sf = os.path.join(output_directory, 'quant.sf')
    mapped_sam = os.path.join(output_directory, 'mapped.sam')
    cmd_parts = [
        salmon_executable, 'quant', '--meta', '--libType', 'A',
        '--threads', n_jobs, '--minScoreFraction', minimum_score_fraction,
        '--index', os.path.join(index_directory, 'salmon_index'),
        '-1', forward_reads, '-2', reverse_reads,
        '--writeUnmappedNames',
    ]
    if salmon_quant_options and str(salmon_quant_options).strip():
        cmd_parts.append(str(salmon_quant_options).strip())
    cmd_parts += ['--output', output_directory]

    validate_outputs = [quant_sf]
    if include_mappings:
        # Write SAM directly via stdout redirection (no shell pipe) so Salmon's exit code is never masked
        cmd_parts += ['--writeMappings', '>', mapped_sam]
        validate_outputs.append(mapped_sam)

    cmd = RunShellCommand(
        command=cmd_parts,
        name='salmon_quant',
        validate_input_filepaths=[forward_reads, reverse_reads],
        validate_output_filepaths=validate_outputs,
    )
    logger.info(f"[{cmd.name}] running command: {cmd.command}")
    cmd.run()
    logger.info(f"[{cmd.name}] duration: {cmd.duration_}")
    logger.info(f"[{cmd.name}] peak memory: {format_bytes(cmd.peak_memory_)}")
    cmd.dump(log_directory)
    cmd.check_status()

    unmapped_path = os.path.join(output_directory, 'aux_info', 'unmapped_names.txt')
    if os.path.exists(unmapped_path):
        os.remove(unmapped_path)

    if salmon_gzip:
        with open(quant_sf, 'rb') as src, gzip.open(quant_sf + '.gz', 'wb') as dst:
            shutil.copyfileobj(src, dst)
        os.remove(quant_sf)

    if include_mappings:
        if not os.path.isfile(mapped_sam) or os.path.getsize(mapped_sam) == 0:
            raise RuntimeError(f"Salmon mapping output missing or empty: {mapped_sam}")
        if alignment_format == 'bam':
            mapped_bam = os.path.join(output_directory, 'mapped.bam')
            subprocess.run([samtools_executable, 'view', '-b', '-h', '-o', mapped_bam, mapped_sam], check=True)
            if not os.path.isfile(mapped_bam) or os.path.getsize(mapped_bam) == 0:
                raise RuntimeError(f"samtools BAM output missing or empty: {mapped_bam}")
            os.remove(mapped_sam)
        elif alignment_format == 'sorted.bam':
            tmp_bam = os.path.join(output_directory, 'mapped.unsorted.bam')
            mapped_sorted = os.path.join(output_directory, 'mapped.sorted.bam')
            try:
                subprocess.run([samtools_executable, 'view', '-b', '-h', '-o', tmp_bam, mapped_sam], check=True)
                subprocess.run([samtools_executable, 'sort', '-@', str(n_jobs), '-o', mapped_sorted, tmp_bam], check=True)
            finally:
                if os.path.exists(tmp_bam):
                    os.remove(tmp_bam)
            if not os.path.isfile(mapped_sorted) or os.path.getsize(mapped_sorted) == 0:
                raise RuntimeError(f"samtools sorted BAM output missing or empty: {mapped_sorted}")
            os.remove(mapped_sam)

    return cmd

def reformat_gene_abundance(df_quant:pd.DataFrame, gene_to_data:dict):
    idx, vals = [], []
    for id_gene, row in tqdm(df_quant.iterrows(), "Removing zero-abundance features"):
        abundance = row['NumReads']; tpm = row['TPM']
        if abundance>0:
            idx.append((gene_to_data[id_gene]['id_genome'], id_gene)); vals.append([abundance, tpm])
    if not idx:
        return pd.DataFrame(
            columns=['number_of_reads', 'tpm'],
            index=pd.MultiIndex.from_tuples([], names=['id_genome', 'id_gene']),
            dtype=float,
        )
    return pd.DataFrame(vals, index=pd.MultiIndex.from_tuples(idx, names=['id_genome','id_gene']), columns=['number_of_reads','tpm'])

def reformat_feature_abundance(df_gene_abundances:pd.DataFrame, gene_to_data:dict, split_feature_abundances:bool):
    acc = defaultdict(lambda: np.zeros(2, dtype=float))
    if split_feature_abundances:
        for (id_genome,id_gene), (abundance,tpm) in tqdm(df_gene_abundances.iterrows(), "Aggregating feature counts (split)"):
            feats = gene_to_data[id_gene]['features']; n=len(feats) if feats else 0
            if n:
                for f in feats: acc[(id_genome,f)] += [abundance/n, tpm/n]
        cols=["number_of_reads(scaled)","tpm(scaled)"]
    else:
        for (id_genome,id_gene), (abundance,tpm) in tqdm(df_gene_abundances.iterrows(), "Aggregating feature counts"):
            feats = gene_to_data[id_gene]['features']
            if feats:
                for f in feats: acc[(id_genome,f)] += [abundance, tpm]
        cols=["number_of_reads","tpm"]
    if not acc:
        return pd.DataFrame(
            columns=cols,
            index=pd.MultiIndex.from_tuples([], names=['id_genome', 'id_feature']),
            dtype=float,
        )
    return pd.DataFrame(acc, index=cols).T.rename_axis(index=['id_genome','id_feature'])

def build_wide_feature_prevalence_matrix(df_feature_abundance:pd.DataFrame, threshold:float=0.0):
    if df_feature_abundance.empty:
        return pd.DataFrame(
            index=pd.Index([], name='id_genome', dtype=object),
            columns=pd.Index([], name='id_feature', dtype=object),
            dtype=np.int32,
        )
    genomes = sorted(df_feature_abundance.index.get_level_values(0).unique()); features = sorted(df_feature_abundance.index.get_level_values(1).unique())
    gi = {g:i for i,g in enumerate(genomes)}; fj = {f:j for j,f in enumerate(features)}
    M = np.zeros((len(genomes), len(features)), dtype=np.int32)
    for (g,f), v in tqdm(df_feature_abundance.iloc[:,0].items(), total=df_feature_abundance.shape[0]):
        if v>threshold: M[gi[g], fj[f]] += 1
    return pd.DataFrame(M, index=pd.Index(genomes,name='id_genome'), columns=pd.Index(features,name='id_feature'))

def build_feature_prevalence_dictionary(df_feature_prevalence_binary:pd.DataFrame):
    return {g:set(prevalence[lambda x: x>0].index) for g, prevalence in df_feature_prevalence_binary.iterrows()}

def build_feature_pathway_dictionary(pathway_db):
    out = defaultdict(set)
    if isinstance(pathway_db, CompiledPathwayDatabase):
        for ko, mods in pathway_db.ko_to_modules.items():
            out[ko].update(mods)
        return out
    if isinstance(pathway_db, (str, Path)):
        _mod_to_kos, ko_to_mods = load_ko_to_modules(pathway_db)
        for ko, mods in ko_to_mods.items():
            out[ko].update(mods)
        return out
    raise TypeError(
        f"Expected CompiledPathwayDatabase or path to modules_table.tsv, got {type(pathway_db).__name__}"
    )

def calculate_pathway_coverage(genome_to_features:dict, pathway_db):
    db = (
        pathway_db
        if isinstance(pathway_db, CompiledPathwayDatabase)
        else build_compiled_module_graphs(pathway_db)
    )
    return calculate_ebi_pathway_coverage(genome_to_features, db)

def aggregate_pathway_abundance_and_append_coverage(df_feature_abundance:pd.DataFrame, feature_to_pathways:dict, coverages:dict, index_names=["id_genome","id_pathway"]):
    cols = df_feature_abundance.columns.tolist() + ['coverage']
    mat = defaultdict(lambda: np.zeros(3, dtype=float))
    for (gid, feat), vals in df_feature_abundance.iterrows():
        for pid in feature_to_pathways.get(feat, ()):
            mat[(gid, pid)][:-1] += vals
    if not mat:
        empty_index = pd.MultiIndex.from_tuples([], names=index_names)
        return pd.DataFrame(columns=cols, index=empty_index, dtype=float)
    for key in mat:
        mat[key] += [0.0, 0.0, coverages.get(key, 0.0)]
    df = pd.DataFrame(mat, index=cols).T
    df.index.names = index_names
    return df

def aggregate_feature_abundance_for_clusters(df_feature_abundance:pd.DataFrame, genome_to_data:dict):
    if df_feature_abundance.empty:
        return pd.DataFrame(
            columns=df_feature_abundance.columns.tolist(),
            index=pd.MultiIndex.from_tuples([], names=['id_genome_cluster', 'id_feature']),
            dtype=float,
        )
    def f(x): gid, feat = x; return (genome_to_data[gid]['id_genome_cluster'], feat)
    out = df_feature_abundance.groupby(f).sum(); out.index = pd.MultiIndex.from_tuples(out.index, names=['id_genome_cluster','id_feature']); return out

def merge_pathway_profiling_tables_as_pandas(profiling_directory:str, data_type:str, level='genomes', metric='number_of_reads', fillna_with_zeros:bool=False, sparse:bool=False):
    check_argument_choice(query=data_type, choices={"feature_abundances","feature_prevalence","feature_prevalence-binary","feature_prevalence-ratio","gene_abundances","pathway_abundances"}); check_argument_choice(query=level, choices={"genomes","genome_clusters"}); check_argument_choice(query=metric, choices={"number_of_reads","tpm","coverage"})
    if (level=='genomes' and data_type=='feature_prevalence-ratio') or (data_type!='pathway_abundances' and metric=='coverage'): raise ValueError('Invalid combination')
    fps = find_profile_tables(profiling_directory, pathway_profile_filename(data_type, level, metric))
    if not fps: raise FileNotFoundError(f"No {data_type}.{level}.parquet in {profiling_directory}")
    out={}
    if data_type in {"feature_abundances","gene_abundances","pathway_abundances"}:
        for fp in tqdm(fps, f"Merging {level}-level {data_type.replace('_',' ')} {metric}"):
            df = pd.read_parquet(fp); add_profile_table(out, fp, df[metric_column(df, data_type, metric)])
    else:
        for fp in tqdm(fps, f"Merging {level}-level {data_type.replace('_',' ')}"):
            df = pd.read_parquet(fp); add_profile_table(out, fp, df.stack())
    X = pd.DataFrame(out).T
    if fillna_with_zeros: X = X.fillna(0 if data_type=='feature_prevalence-binary' else 0.0)
    if sparse: X = X.astype(pd.SparseDtype('int' if data_type=='feature_prevalence-binary' else 'float', 0 if data_type=='feature_prevalence-binary' else 0.0))
    return X

def merge_pathway_profiling_tables_as_xarray(profiling_directory:str, data_type:str, level='genomes', metric='number_of_reads', fillna_with_zeros:bool=False):
    check_argument_choice(query=data_type, choices={"feature_abundances","feature_prevalence","feature_prevalence-binary","feature_prevalence-ratio","pathway_abundances"}); check_argument_choice(query=level, choices={"genomes","genome_clusters"}); check_argument_choice(query=metric, choices={"number_of_reads","tpm","coverage"})
    if (level=='genomes' and data_type=='feature_prevalence-ratio') or (data_type!='pathway_abundances' and metric=='coverage'): raise ValueError('Invalid combination')
    fps = find_profile_tables(profiling_directory, pathway_profile_filename(data_type, level, metric))
    if not fps: raise FileNotFoundError(f"No {data_type}.{level}.parquet in {profiling_directory}")
    out={}
    if data_type in {"feature_abundances","pathway_abundances"}:
        varlbl = data_type.split('_')[0] + 's'
        for fp in tqdm(fps, f"Merging {level}-level {data_type.replace('_',' ')} {metric}"):
            df = pd.read_parquet(fp); df = df[metric_column(df, data_type, metric)].unstack(); add_profile_table(out, fp, xr.DataArray(df.values, coords=[(level, df.index), (varlbl, df.columns)]))
    else:
        varlbl = data_type.split('_')[0] + 's'
        for fp in tqdm(fps, f"Merging {level}-level {data_type.replace('_',' ')}"):
            df = pd.read_parquet(fp); add_profile_table(out, fp, xr.DataArray(df.values, coords=[(level, df.index), (varlbl, df.columns)]))
    X = xr.concat(out.values(), dim='samples'); X['samples'] = list(out.keys())
    if data_type in {"feature_prevalence-binary", "feature_prevalence"}:
        target_dtype = np.int8 if data_type == "feature_prevalence-binary" else np.int32
        fill_sentinel = target_dtype(-1)
        vals = X.values
        if vals.dtype.kind == "f":
            nan_mask = np.isnan(vals)
            non_nan = vals[~nan_mask]
        else:
            nan_mask = np.zeros(vals.shape, dtype=bool)
            non_nan = vals.ravel()

        if non_nan.size > 0:
            if not np.all(np.isfinite(non_nan)):
                raise ValueError(f"Non-finite values in {data_type} ({level})")
            if data_type == "feature_prevalence-binary":
                if not np.all((non_nan == 0) | (non_nan == 1)):
                    raise ValueError(f"{data_type} ({level}) contains values outside {{0, 1}}")
            else:
                if np.any(non_nan < 0) or np.any(non_nan > np.iinfo(np.int32).max):
                    raise ValueError(f"{data_type} ({level}) contains counts outside [0, int32.max]")
                if not np.all(np.equal(np.mod(non_nan, 1), 0)):
                    raise ValueError(f"{data_type} ({level}) contains non-integer counts")

        has_missing = bool(np.any(nan_mask))
        if fillna_with_zeros:
            filled = np.where(nan_mask, 0, vals) if has_missing else vals
            X = xr.DataArray(filled.astype(target_dtype), coords=X.coords, dims=X.dims)
        elif has_missing:
            encoded = np.where(nan_mask, fill_sentinel, vals).astype(target_dtype)
            X = xr.DataArray(encoded, coords=X.coords, dims=X.dims)
            X.encoding["_FillValue"] = fill_sentinel
        else:
            X = xr.DataArray(vals.astype(target_dtype), coords=X.coords, dims=X.dims)
    else:
        X = X.astype(np.float32)
        if fillna_with_zeros:
            X = X.fillna(0.0)
    return X
