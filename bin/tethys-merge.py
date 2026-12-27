#!/usr/bin/env python
# Portions adapted from Leviathan, commit ecb9f2c (July 21, 2025).
# Copyright 2025 Josh L. Espinoza.
# Licensed under the Apache License, Version 2.0.
#
# Modified by the tethys-nf contributors for Nextflow integration,
# EMBL-EBI pathway scoring, input/integrity validation, and profiling correctness.
# See LICENSE and NOTICE.
import sys
import os
import re
import argparse
import hashlib
import json
import shutil
import tempfile
from pathlib import Path
from collections import defaultdict
from itertools import product, chain
from pandas.errors import EmptyDataError
from tqdm import tqdm
import xarray as xr

from pyexeggutor import (
    build_logger,
    format_bytes,
)

from tethys.profile_taxonomy import (
    merge_taxonomic_profiling_tables_as_xarray,
)
from tethys.profile_pathway import (
    merge_pathway_profiling_tables_as_xarray,
)
from tethys.utils import (
    discover_profile_samples,
)

__program__ = os.path.split(sys.argv[0])[-1]


_SHA256_HEX_RE = re.compile(r"^[0-9a-fA-F]{64}$")
_VALID_CDS_INDEXING_MODES = {"all_cds", "annotated_only"}


def _sha256_file(filepath):
    h = hashlib.sha256()
    with open(filepath, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def _load_sample_provenance(output_dir):
    out_path = Path(output_dir)
    for candidate in (out_path.parent / "run_provenance.json", out_path / "run_provenance.json"):
        if candidate.is_file():
            data = json.loads(candidate.read_text(encoding="utf-8"))
            if not isinstance(data, dict):
                raise ValueError(f"Malformed run_provenance.json (expected JSON object): {candidate}")
            return data, candidate
    return None, None


def _parse_expected_samples(raw_expected):
    if not raw_expected:
        return None
    candidate = Path(raw_expected)
    if candidate.is_file():
        tokens = [line.strip() for line in candidate.read_text(encoding="utf-8").splitlines() if line.strip()]
    else:
        tokens = [tok.strip() for tok in raw_expected.split(",") if tok.strip()]
    if not tokens:
        raise ValueError("--expected_samples did not contain any sample IDs")
    if len(set(tokens)) != len(tokens):
        raise ValueError("--expected_samples contains duplicate sample IDs")
    return set(tokens)


def validate_merge_inputs(
    tax_dir,
    func_dir,
    index_directory,
    expected_samples,
    require_provenance,
    logger,
):
    tax_samples = discover_profile_samples(tax_dir) if tax_dir else None
    func_samples = discover_profile_samples(func_dir) if func_dir else None

    if tax_samples is not None and not tax_samples:
        raise FileNotFoundError(f"No taxonomic sample output directories found in {tax_dir}")
    if func_samples is not None and not func_samples:
        raise FileNotFoundError(f"No functional sample output directories found in {func_dir}")

    if tax_samples is not None and func_samples is not None:
        tax_ids = set(tax_samples.keys())
        func_ids = set(func_samples.keys())
        if tax_ids != func_ids:
            tax_only = sorted(tax_ids - func_ids)
            func_only = sorted(func_ids - tax_ids)
            raise ValueError(
                f"Sample set mismatch between taxonomic and functional profiles "
                f"(tax_only={tax_only}, func_only={func_only})"
            )
        cohort_ids = tax_ids
    else:
        cohort_ids = set((tax_samples or func_samples or {}).keys())

    if expected_samples is not None and cohort_ids != expected_samples:
        missing = sorted(expected_samples - cohort_ids)
        extra = sorted(cohort_ids - expected_samples)
        raise ValueError(
            f"Discovered samples do not match --expected_samples (missing={missing}, extra={extra})"
        )

    provenance_entries = []
    missing_provenance = []
    for branch_name, branch_map in (("tax", tax_samples), ("func", func_samples)):
        if not branch_map:
            continue
        for sample_id, output_dir in branch_map.items():
            prov, prov_path = _load_sample_provenance(output_dir)
            if prov is None:
                missing_provenance.append(f"{branch_name}:{sample_id}")
            else:
                raw_sha = prov.get("index_sha256")
                raw_id = prov.get("index_id")
                has_sha = isinstance(raw_sha, str) and bool(raw_sha.strip())
                has_id = isinstance(raw_id, str) and bool(raw_id.strip())
                if require_provenance:
                    if not has_sha:
                        raise ValueError(
                            f"Strict provenance at {prov_path} requires explicit 64-hex SHA-256 'index_sha256'"
                        )
                    sha_val = raw_sha.strip()
                    if not _SHA256_HEX_RE.fullmatch(sha_val):
                        raise ValueError(
                            f"Strict provenance at {prov_path} requires a 64-hex SHA-256 'index_sha256', got {sha_val!r}"
                        )
                    norm_index_id = sha_val.lower()
                    is_hex_digest = True
                else:
                    if has_sha:
                        raw_val = raw_sha.strip()
                    elif has_id:
                        raw_val = raw_id.strip()
                    else:
                        raise ValueError(
                            f"Malformed provenance at {prov_path}: missing non-empty 'index_sha256' or 'index_id'"
                        )
                    is_hex_digest = bool(_SHA256_HEX_RE.fullmatch(raw_val))
                    # Normalize case only for validated 64-hex SHA-256 digests; preserve exact case for legacy opaque IDs.
                    norm_index_id = raw_val.lower() if is_hex_digest else raw_val
                policy = prov.get("detection_policy")
                if require_provenance and (not isinstance(policy, str) or not policy.strip()):
                    raise ValueError(
                        f"Strict provenance at {prov_path} requires a non-empty 'detection_policy'"
                    )
                norm_policy = policy.strip() if isinstance(policy, str) and policy.strip() else None
                raw_cds_mode = prov.get("cds_indexing_mode")
                if raw_cds_mode is None:
                    norm_cds_mode = None
                else:
                    if not isinstance(raw_cds_mode, str) or raw_cds_mode.strip() not in _VALID_CDS_INDEXING_MODES:
                        raise ValueError(
                            f"Invalid 'cds_indexing_mode' at {prov_path}: {raw_cds_mode!r}; "
                            f"expected one of {sorted(_VALID_CDS_INDEXING_MODES)}"
                        )
                    norm_cds_mode = raw_cds_mode.strip()
                provenance_entries.append((branch_name, sample_id, norm_index_id, norm_policy, prov_path, is_hex_digest, norm_cds_mode))

    if require_provenance and missing_provenance:
        raise ValueError(
            f"Missing required run_provenance.json for sample(s): {', '.join(sorted(missing_provenance))}"
        )
    if provenance_entries and missing_provenance:
        raise ValueError(
            f"Mixed provenance state: some samples carry run_provenance.json while others do not: "
            f"{', '.join(sorted(missing_provenance))}"
        )

    if provenance_entries:
        index_ids = {entry[2] for entry in provenance_entries}
        if len(index_ids) > 1:
            details = ", ".join(f"{b}:{s}={iid}" for b, s, iid, _, _, _, _ in provenance_entries)
            raise ValueError(f"Mixed index identities across merged samples: {details}")
        policies = {entry[3] for entry in provenance_entries if entry[3] is not None}
        if len(policies) > 1:
            raise ValueError(f"Mixed detection policies across merged samples: {sorted(policies)}")
        func_entries = [entry for entry in provenance_entries if entry[0] == "func"]
        func_with_mode = [entry for entry in func_entries if entry[6] is not None]
        func_without_mode = [entry for entry in func_entries if entry[6] is None]
        if func_with_mode and func_without_mode:
            missing_mode_ids = ", ".join(sorted(entry[1] for entry in func_without_mode))
            raise ValueError(
                f"Mixed CDS indexing mode provenance across functional samples "
                f"(missing 'cds_indexing_mode' for: {missing_mode_ids})"
            )
        cds_modes = {entry[6] for entry in provenance_entries if entry[6] is not None}
        if len(cds_modes) > 1:
            raise ValueError(f"Mixed CDS indexing modes across merged samples: {sorted(cds_modes)}")

        if index_directory:
            md5_path = Path(index_directory) / "md5hashes.json"
            if require_provenance and not md5_path.is_file():
                raise FileNotFoundError(
                    f"Strict provenance verification requires index manifest {md5_path}, which is missing"
                )
            if md5_path.is_file():
                expected_idx_sha = _sha256_file(md5_path)
                recorded_idx_id = next(iter(index_ids))
                recorded_is_hex = any(entry[5] for entry in provenance_entries)
                if (require_provenance or recorded_is_hex) and recorded_idx_id.lower() != expected_idx_sha.lower():
                    raise ValueError(
                        f"Sample provenance index SHA-256 '{recorded_idx_id}' does not match "
                        f"--index_directory md5hashes.json SHA-256 '{expected_idx_sha}'"
                    )
            cfg_path = Path(index_directory) / "config.json"
            if cfg_path.is_file():
                index_cfg = json.loads(cfg_path.read_text(encoding="utf-8"))
                expected_cds_mode = index_cfg.get("cds_indexing_mode")
                if expected_cds_mode is not None:
                    if not isinstance(expected_cds_mode, str) or expected_cds_mode not in _VALID_CDS_INDEXING_MODES:
                        raise ValueError(
                            f"Invalid 'cds_indexing_mode' in {cfg_path}: {expected_cds_mode!r}; "
                            f"expected one of {sorted(_VALID_CDS_INDEXING_MODES)}"
                        )
                    for branch_name, sample_id, _, _, prov_path, _, sample_cds_mode in provenance_entries:
                        if branch_name == "func" and require_provenance and sample_cds_mode is None:
                            raise ValueError(
                                f"Strict provenance at {prov_path} requires 'cds_indexing_mode' "
                                f"matching index config ({expected_cds_mode!r})"
                            )
                        if sample_cds_mode is not None and sample_cds_mode != expected_cds_mode:
                            raise ValueError(
                                f"Sample provenance cds_indexing_mode '{sample_cds_mode}' at {prov_path} "
                                f"does not match --index_directory config.json cds_indexing_mode '{expected_cds_mode}'"
                            )
    elif cohort_ids:
        logger.warning(
            "No per-sample run_provenance.json found; cross-run index identity is unverified (legacy profile mode)"
        )


def load_index_config(index_directory, logger):
    if not index_directory:
        logger.warning("No --index_directory provided; treating all merge artifact groups as required")
        return {}
    config_path = os.path.join(index_directory, "config.json")
    if not os.path.exists(config_path):
        logger.warning(f"Index config not found at {config_path}; treating all merge artifact groups as required")
        return {}
    with open(config_path) as handle:
        return json.load(handle)


def run_merge_step(logger, description, optional, callback):
    try:
        return callback()
    except FileNotFoundError as error:
        if optional:
            logger.warning(f"Skipping optional {description}: {error}")
            return None
        raise


def main(args=None):
    python_executable = sys.executable
    script_directory  =  os.path.dirname(os.path.abspath( __file__ ))
    script_filename = __program__
    description = """
    Running: {} v{} via Python v{} | {}""".format(__program__, sys.version.split(" ")[0], python_executable, script_filename)
    usage = f"{__program__} -t path/to/profiling/tax -p path/to/profiling/pathway -o path/to/output/"
    epilog = "Tethys"

    parser = argparse.ArgumentParser(description=description, usage=usage, epilog=epilog, formatter_class=argparse.RawTextHelpFormatter)
    parser.add_argument("-t","--taxonomic_profiling_directory", type=str, help = "path/to/profiling/taxonomy/")
    parser.add_argument("-p","--pathway_profiling_directory", type=str, help = "path/to/profiling/pathway/")
    parser.add_argument("-o","--output_directory", type=str,  help = "path/to/output_directory")
    parser.add_argument("-d","--index_directory", type=str, help = "path/to/tethys index; config controls optional merge groups")
    parser.add_argument("-z","--fillna_with_zeros", action="store_true")
    parser.add_argument("-e", "--xarray_engine", type=str, choices={"h5netcdf", "netcdf4"}, default="h5netcdf")
    parser.add_argument("-c", "--xarray_compression_level", type=int, choices=set(range(0, 10)), default=4)
    parser.add_argument("--expected_samples", type=str, default=None, help="Optional comma-separated sample IDs or file path to validate merged cohort membership")
    parser.add_argument("--require_provenance", action="store_true", help="Require verified per-sample run_provenance.json matching index and policy across all merged samples")
    
    opts = parser.parse_args()
    opts.script_directory  = script_directory
    opts.script_filename = script_filename

    logger = build_logger("tethys merge")
    logger.info(f"Command: {sys.argv}")
    expected_samples = _parse_expected_samples(opts.expected_samples)
    validate_merge_inputs(
        tax_dir=opts.taxonomic_profiling_directory,
        func_dir=opts.pathway_profiling_directory,
        index_directory=opts.index_directory,
        expected_samples=expected_samples,
        require_provenance=bool(opts.require_provenance),
        logger=logger,
    )
    config = load_index_config(opts.index_directory, logger)
    contains_genome_cluster_mapping = config.get("contains_genome_cluster_mapping", True)
    contains_pathways = config.get("contains_pathways", True)

    staging_dirs = {}
    staged_outputs = []

    def get_staging_dir(target_outdir):
        os.makedirs(target_outdir, exist_ok=True)
        if target_outdir not in staging_dirs:
            staging_dirs[target_outdir] = tempfile.mkdtemp(prefix=".tethys_merge_staging_", dir=target_outdir)
        return staging_dirs[target_outdir]

    try:
        if opts.taxonomic_profiling_directory:
            outdir = opts.output_directory or opts.taxonomic_profiling_directory
            stage_dir = get_staging_dir(outdir)
            for level in ["genomes", "genome_clusters"]:
                optional = level == "genome_clusters" and not contains_genome_cluster_mapping
                filename = f"taxonomic_abundance.{level}.nc"
                staged_path = os.path.join(stage_dir, filename)
                final_path = os.path.join(outdir, filename)

                def merge_taxonomy_level():
                    X = merge_taxonomic_profiling_tables_as_xarray(
                        profiling_directory=opts.taxonomic_profiling_directory, 
                        level=level, 
                        fillna_with_zeros=bool(opts.fillna_with_zeros), 
                    )
                    est_bytes = sum(int(X[v].nbytes) for v in X.data_vars)
                    logger.info(
                        f"Writing {filename}: dims={dict(X.sizes)}, vars={list(X.data_vars)}, "
                        f"uncompressed_dense={format_bytes(est_bytes)}"
                    )
                    if opts.xarray_compression_level:
                        for v in X.data_vars:
                            X[v].encoding.update({"compression": "gzip", "compression_opts": opts.xarray_compression_level})
                    X.to_netcdf(staged_path, engine=opts.xarray_engine, mode="w")
                    del X
                    staged_outputs.append((staged_path, final_path))

                run_merge_step(logger, f"{level} taxonomy", optional, merge_taxonomy_level)

        if opts.pathway_profiling_directory:
            outdir = opts.output_directory or opts.pathway_profiling_directory
            stage_dir = get_staging_dir(outdir)

            levels = ["genomes", "genome_clusters"]
            abundance_data_types = ["feature_abundances", "pathway_abundances"]
            prevalence_data_types = ["feature_prevalence", "feature_prevalence-binary", "feature_prevalence-ratio"]
            metrics = ["number_of_reads", "tpm", "coverage"]
            grouped_specs = defaultdict(list)
            for level, data_type, metric in chain(
                product(levels, abundance_data_types, metrics),
                product(levels, prevalence_data_types, ["number_of_reads"]),
            ):
                illegal_conditions = [
                    (level == "genomes") and (data_type == "feature_prevalence-ratio"),
                    (data_type != "pathway_abundances") and (metric == "coverage"),
                ]
                if any(illegal_conditions):
                    continue
                optional = (
                    (level == "genome_clusters" and not contains_genome_cluster_mapping)
                    or (data_type == "pathway_abundances" and not contains_pathways)
                )
                group = (data_type.split("_")[0], level)
                name = metric if "abundances" in data_type else data_type.split("_")[-1]
                grouped_specs[group].append((data_type, metric, name, optional))

            for group, specs in grouped_specs.items():
                level = group[1]
                filename = f"{group[0]}.{level}.nc"
                staged_path = os.path.join(stage_dir, filename)
                final_path = os.path.join(outdir, filename)
                ds = xr.Dataset()
                for data_type, metric, name, optional in specs:
                    def _load_var(dt=data_type, m=metric, lv=level):
                        return merge_pathway_profiling_tables_as_xarray(
                            profiling_directory=opts.pathway_profiling_directory,
                            data_type=dt,
                            level=lv,
                            metric=m,
                            fillna_with_zeros=bool(opts.fillna_with_zeros),
                        )

                    arr = run_merge_step(logger, f"{data_type}.{level}.{metric}", optional, _load_var)
                    if arr is not None:
                        ds[name] = arr
                        if opts.xarray_compression_level:
                            ds[name].encoding.update({"compression": "gzip", "compression_opts": opts.xarray_compression_level})

                if ds.data_vars:
                    est_bytes = sum(int(ds[v].nbytes) for v in ds.data_vars)
                    logger.info(
                        f"Writing {filename}: dims={dict(ds.sizes)}, vars={list(ds.data_vars)}, "
                        f"uncompressed_dense={format_bytes(est_bytes)}"
                    )
                    ds.to_netcdf(staged_path, engine=opts.xarray_engine, mode="w")
                    staged_outputs.append((staged_path, final_path))
                ds.close()
                del ds

        for staged_path, _ in staged_outputs:
            if not os.path.isfile(staged_path) or os.path.getsize(staged_path) == 0:
                raise RuntimeError(f"Staged merge artifact is missing or empty: {staged_path}")

        for staged_path, final_path in staged_outputs:
            os.replace(staged_path, final_path)
    finally:
        for stage_dir in staging_dirs.values():
            shutil.rmtree(stage_dir, ignore_errors=True)

    logger.info("Completed tethys-merge")

if __name__ == "__main__":
    main()
