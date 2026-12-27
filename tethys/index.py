#!/usr/bin/env python
# Portions adapted from Leviathan, commit ecb9f2c (July 21, 2025).
# Copyright 2025 Josh L. Espinoza.
# Licensed under the Apache License, Version 2.0.
#
# Modified by the tethys-nf contributors for Nextflow integration,
# EMBL-EBI pathway scoring, input/integrity validation, and profiling correctness.
# See LICENSE and NOTICE.
import ast, hashlib, json, re, sys, os, argparse, warnings, subprocess, shutil, tempfile
from collections import defaultdict
from pathlib import Path
from pandas.errors import EmptyDataError
from tqdm import tqdm

__program__ = os.path.split(sys.argv[0])[-1]

_SHA256_HEX_RE = re.compile(r"^[0-9a-fA-F]{64}$")

SALMON_INDEX_REQUIRED_FILES: tuple[str, ...] = (
    "seq.bin",
    "info.json",
    "pre_indexing.log",
    "ref_indexing.log",
    "ctable.bin",
    "refAccumLengths.bin",
    "mphf.bin",
    "versionInfo.json",
    "duplicate_clusters.tsv",
    "ctg_offsets.bin",
    "reflengths.bin",
    "pos.bin",
    "refseq.bin",
    "complete_ref_lens.bin",
    "rank.bin",
)

MANIFEST_EXCLUDED_TOPLEVEL_DIRS: frozenset[str] = frozenset({"logs", "tmp"})


def parse_feature_collection(raw: str, *, line_no: int | None = None, allow_empty: bool = False) -> set[str]:
    """Safely parse a serialized collection of feature strings without eval()."""
    loc = f" at line {line_no}" if line_no is not None else ""
    text = (raw or "").strip()
    if not text:
        raise ValueError(f"Empty feature collection{loc}")
    if allow_empty and text == "set()":
        return set()
    try:
        parsed = ast.literal_eval(text)
    except (ValueError, SyntaxError, TypeError, MemoryError, RecursionError) as exc:
        raise ValueError(f"Invalid feature collection literal{loc}: {text[:80]!r}") from exc
    if not isinstance(parsed, (set, frozenset, list, tuple)):
        raise ValueError(
            f"Feature collection{loc} must be a set/list/tuple of strings, got {type(parsed).__name__}"
        )
    if not parsed:
        if allow_empty:
            return set()
        raise ValueError(f"Feature collection{loc} must not be empty")
    out: set[str] = set()
    for item in parsed:
        if not isinstance(item, str) or not item.strip():
            raise ValueError(f"Feature collection{loc} contains invalid feature token: {item!r}")
        out.add(item.strip())
    return out


def sha256_file(path: str | Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def md5_file(path: str | Path) -> str:
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_file_sha256(path: str | Path, expected_sha256: str, label: str = "file") -> str:
    expected = (expected_sha256 or "").strip()
    if not _SHA256_HEX_RE.fullmatch(expected):
        raise ValueError(f"Invalid expected SHA-256 for {label}: {expected_sha256!r} (expected 64 hex chars)")
    target = Path(path)
    if not target.is_file():
        raise FileNotFoundError(f"Missing {label}: {target}")
    actual = sha256_file(target)
    if actual.lower() != expected.lower():
        raise ValueError(
            f"SHA-256 mismatch for {label} ({target}): expected {expected.lower()}, got {actual.lower()}"
        )
    return actual


def build_index_md5_manifest(index_directory: str | Path) -> dict[str, str]:
    """Compute canonical POSIX index-relative MD5 digests for scientific index artifacts.

    Covers config.json, database/**, salmon_index/** (including any dot-prefixed
    files inside scientific subdirectories), while excluding md5hashes.json itself,
    top-level hidden staging/backup entries, and mutable top-level logs/ and tmp/.
    """
    root = Path(index_directory)
    if not root.is_dir():
        raise FileNotFoundError(f"Index directory not found: {root}")
    manifest: dict[str, str] = {}
    for path in sorted(root.rglob("*")):
        if not path.is_file():
            continue
        rel_path = path.relative_to(root)
        parts = rel_path.parts
        if parts and parts[0].startswith("."):
            continue
        rel = rel_path.as_posix()
        if rel == "md5hashes.json":
            continue
        if parts and parts[0] in MANIFEST_EXCLUDED_TOPLEVEL_DIRS:
            continue
        manifest[rel] = md5_file(path)
    return manifest


def collect_salmon_index_relpaths(
    index_directory: str | Path,
    manifest: dict[str, str] | None = None,
) -> list[str]:
    """Return canonical POSIX relpaths for all required and present Salmon index files."""
    root = Path(index_directory)
    rels: set[str] = {f"salmon_index/{fn}" for fn in SALMON_INDEX_REQUIRED_FILES}
    salmon_dir = root / "salmon_index"
    if salmon_dir.is_dir():
        for path in sorted(salmon_dir.rglob("*")):
            if not path.is_file():
                continue
            rels.add(path.relative_to(root).as_posix())
    if manifest is not None:
        for key in manifest:
            if key.startswith("salmon_index/"):
                rels.add(key)
    return sorted(rels)


def required_index_artifacts(
    index_directory: str | Path,
    *,
    mode: str,
    config: dict | None = None,
    manifest: dict[str, str] | None = None,
) -> list[str]:
    """Return the required canonical POSIX relpaths for a given consumer mode."""
    root = Path(index_directory)
    cfg = config or {}
    if mode == "taxonomy":
        return [
            "config.json",
            "database/genome_to_data.pkl.gz",
            "database/genomes.syldb",
        ]
    if mode == "pathway":
        rels = [
            "config.json",
            "database/gene_to_data.pkl.gz",
            "database/genome_to_data.pkl.gz",
        ]
        if cfg.get("contains_pathways", False):
            rels.append("database/modules_table.tsv")
        rels.extend(collect_salmon_index_relpaths(root, manifest=manifest))
        return rels
    if mode == "update_with_genomes":
        rels = [
            "config.json",
            "database/gene_to_data.pkl.gz",
            "database/genome_to_data.pkl.gz",
        ]
        if cfg.get("contains_pathways", False):
            rels.append("database/modules_table.tsv")
        if (
            cfg.get("contains_genome_filepaths", False)
            or (root / "database" / "genomes.syldb").is_file()
            or (manifest is not None and "database/genomes.syldb" in manifest)
        ):
            rels.append("database/genomes.syldb")
        rels.extend(collect_salmon_index_relpaths(root, manifest=manifest))
        return rels
    if mode == "full":
        rels = [
            "config.json",
            "database/gene_to_data.pkl.gz",
            "database/genome_to_data.pkl.gz",
            "database/genomes.syldb",
        ]
        if cfg.get("contains_pathways", False):
            rels.append("database/modules_table.tsv")
        rels.extend(collect_salmon_index_relpaths(root, manifest=manifest))
        return rels
    raise ValueError(f"Unknown index artifact mode: {mode!r}")


def publish_staged_files_with_rollback(
    target_root: str | Path,
    stage_root: str | Path,
    relpaths: list[str],
    *,
    replace_fn=os.replace,
) -> None:
    """Publish staged files into target_root with backup-and-rollback recovery.

    Snapshots existing live files before replacing anything. If any replacement
    fails, all modified/created targets are restored from the backup (or removed
    if newly introduced) so the original index remains mutually consistent.
    """
    target = Path(target_root)
    stage = Path(stage_root)
    normalized_rels: list[str] = []
    seen: set[str] = set()
    for rel in relpaths:
        canon = str(rel).replace("\\", "/").lstrip("./")
        if canon not in seen:
            seen.add(canon)
            normalized_rels.append(canon)

    for rel in normalized_rels:
        staged_path = stage / rel
        if not staged_path.is_file():
            raise FileNotFoundError(f"Missing staged file for publication: {staged_path}")

    backup_dir = Path(tempfile.mkdtemp(prefix=".tethys_backup_", dir=str(target)))
    existed: dict[str, bool] = {}
    applied: list[str] = []
    current_rel: str | None = None
    try:
        for rel in normalized_rels:
            live_path = target / rel
            if live_path.is_file():
                backup_path = backup_dir / rel
                backup_path.parent.mkdir(parents=True, exist_ok=True)
                shutil.copy2(live_path, backup_path)
                existed[rel] = True
            else:
                existed[rel] = False

        for rel in normalized_rels:
            current_rel = rel
            staged_path = stage / rel
            live_path = target / rel
            live_path.parent.mkdir(parents=True, exist_ok=True)
            replace_fn(str(staged_path), str(live_path))
            applied.append(rel)
            current_rel = None
    except BaseException:
        to_restore = list(reversed(applied))
        if current_rel is not None and current_rel not in to_restore:
            to_restore.insert(0, current_rel)
        rollback_errors: list[str] = []
        for rel in to_restore:
            live_path = target / rel
            backup_path = backup_dir / rel
            try:
                if existed.get(rel, False):
                    if backup_path.is_file():
                        live_path.parent.mkdir(parents=True, exist_ok=True)
                        os.replace(str(backup_path), str(live_path))
                else:
                    if live_path.exists():
                        live_path.unlink()
            except Exception as rb_exc:
                rollback_errors.append(f"{rel}: {rb_exc}")
        if rollback_errors:
            raise RuntimeError(
                f"Index publication failed and rollback encountered errors: {'; '.join(rollback_errors)}"
            )
        raise
    finally:
        shutil.rmtree(backup_dir, ignore_errors=True)


def normalize_index_manifest(manifest: dict[str, str]) -> dict[str, str]:
    """Normalize index manifest keys to canonical index-relative POSIX paths.

    Accepts canonical keys (e.g. 'database/gene_to_data.pkl.gz', 'config.json')
    and unambiguously prefixed legacy keys produced by older directory-prefix writers
    (e.g. 'build/tethys/index/database/gene_to_data.pkl.gz'). Rejects conflicting
    duplicate normalized keys with differing digests.
    """
    normalized: dict[str, str] = {}
    known_roots = ("database/", "salmon_index/", "logs/", "tmp/")
    for raw_key, raw_digest in manifest.items():
        key = str(raw_key).replace("\\", "/").lstrip("./")
        digest = str(raw_digest).strip().lower()
        canonical = key
        if key != "config.json" and not any(key.startswith(prefix) for prefix in known_roots):
            if key.endswith("/config.json"):
                canonical = "config.json"
            else:
                for prefix in known_roots:
                    marker = f"/{prefix}"
                    idx = key.rfind(marker)
                    if idx != -1:
                        canonical = key[idx + 1 :]
                        break
        if canonical in normalized and normalized[canonical] != digest:
            raise ValueError(
                f"Conflicting manifest entries normalized to '{canonical}': "
                f"{normalized[canonical]} vs {digest}"
            )
        normalized[canonical] = digest
    return normalized


def write_sample_provenance(
    output_dir: str | Path,
    index_directory: str | Path,
    *,
    branch: str,
    detection_policy: str = "legacy_gt_zero",
    pathway_engine: str | None = None,
    cds_indexing_mode: str | None = None,
) -> Path:
    """Emit per-sample run_provenance.json referencing the index manifest SHA-256."""
    manifest_path = Path(index_directory) / "md5hashes.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(
            f"Cannot write run_provenance.json: missing index manifest {manifest_path}"
        )
    payload = {
        "schema_version": 1,
        "branch": branch,
        "index_sha256": sha256_file(manifest_path),
        "detection_policy": detection_policy,
    }
    if pathway_engine:
        payload["pathway_engine"] = pathway_engine
    if cds_indexing_mode:
        payload["cds_indexing_mode"] = cds_indexing_mode
    out_path = Path(output_dir) / "run_provenance.json"
    out_path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return out_path


def verify_index_integrity(
    index_directory: str | Path,
    required_relpaths: list[str],
    *,
    expected_manifest_sha256: str | None = None,
    allow_unverified_legacy: bool = False,
    verify_salmon_tree: bool = False,
) -> dict[str, str] | None:
    """Verify index manifest and artifact digests BEFORE any pickle.load() or profiler call."""
    root = Path(index_directory)
    manifest_path = root / "md5hashes.json"

    if expected_manifest_sha256 is not None and allow_unverified_legacy:
        raise ValueError(
            "Cannot combine expected_manifest_sha256 with allow_unverified_legacy=True"
        )

    if expected_manifest_sha256 is not None:
        if not manifest_path.is_file():
            raise FileNotFoundError(
                f"Missing index manifest required by --index_manifest_sha256: {manifest_path}"
            )
        verify_file_sha256(manifest_path, expected_manifest_sha256, label="index md5hashes.json")

    manifest: dict[str, str] | None = None
    if manifest_path.is_file():
        parsed = json.loads(manifest_path.read_text(encoding="utf-8"))
        if not isinstance(parsed, dict):
            raise ValueError(f"Malformed index manifest (expected JSON object): {manifest_path}")
        manifest = normalize_index_manifest({str(k): str(v) for k, v in parsed.items()})
    elif not allow_unverified_legacy:
        raise FileNotFoundError(
            f"Missing index manifest: {manifest_path}. "
            "Current-format indexes require md5hashes.json for integrity verification; "
            "pass --allow_unverified_legacy_index only for legacy manifest-free indexes."
        )

    rels_to_check: list[str] = []
    seen: set[str] = set()
    for rel in required_relpaths:
        canonical_rel = str(rel).replace("\\", "/").lstrip("./")
        if canonical_rel not in seen:
            seen.add(canonical_rel)
            rels_to_check.append(canonical_rel)
    if verify_salmon_tree:
        for rel in collect_salmon_index_relpaths(root, manifest=manifest):
            if rel not in seen:
                seen.add(rel)
                rels_to_check.append(rel)

    for canonical_rel in rels_to_check:
        target = root / canonical_rel
        if not target.is_file():
            raise FileNotFoundError(f"Missing required index artifact: {target}")
        if manifest is not None:
            expected_md5 = manifest.get(canonical_rel)
            if expected_md5 is None:
                raise ValueError(
                    f"Index manifest {manifest_path} is missing required digest entry for '{canonical_rel}'"
                )
            actual_md5 = md5_file(target)
            if actual_md5.lower() != expected_md5.strip().lower():
                raise ValueError(
                    f"MD5 mismatch for index artifact '{canonical_rel}' ({target}): "
                    f"expected {expected_md5.strip().lower()}, got {actual_md5.lower()}"
                )
    return manifest

from pyexeggutor import (
    open_file_reader,
    read_pickle, 
    read_json,
    get_timestamp,
    format_bytes,
    get_file_size,
    profile_peak_memory,
    RunShellCommand,
)

@profile_peak_memory
def process_genomic_databases_and_check_inputs(fasta, feature_mapping, genomes, logger, config):
    import pyfastx
    genes_from_fasta = set()
    for id, seq in tqdm(pyfastx.Fasta(fasta, build_index=False), f"Loading fasta: {fasta}"):
        genes_from_fasta.add(id)
    gene_to_data = defaultdict(dict)
    genome_to_data = defaultdict(dict)
    features_from_data = set()
    with open_file_reader(feature_mapping) as f:
        first_line = f.readline().strip()
        assert "\t" in first_line
        fields = first_line.split("\t")
        assert len(fields) in {3,4}, "Expecting fields: [id_gene, features, id_genome, (Optional: id_genome_cluster)]"
        contains_genome_cluster_mapping = len(fields) == 4
        if len(fields) == 3:
            id_gene, features, id_genome  = fields
            gene_to_data[id_gene]["features"] = parse_feature_collection(features, line_no=1, allow_empty=True)
            gene_to_data[id_gene]["id_genome"] = id_genome
            gene_to_data[id_gene]["id_genome_cluster"] = None
            genome_to_data[id_genome]["id_genome_cluster"] = None
            for line_no, line in enumerate(tqdm(f, f"Loading feature mapping: {feature_mapping}"), start=2):
                line = line.strip()
                if line:
                    id_gene, features, id_genome = line.split("\t")
                    gene_to_data[id_gene]["features"] = parse_feature_collection(features, line_no=line_no, allow_empty=True)
                    gene_to_data[id_gene]["id_genome"] = id_genome
                    gene_to_data[id_gene]["id_genome_cluster"] = None
                    genome_to_data[id_genome]["id_genome_cluster"] = None
        elif len(fields) == 4:
            id_gene, features, id_genome, id_genome_cluster  = fields
            gene_to_data[id_gene]["features"] = parse_feature_collection(features, line_no=1, allow_empty=True)
            gene_to_data[id_gene]["id_genome"] = id_genome
            gene_to_data[id_gene]["id_genome_cluster"] = id_genome_cluster
            genome_to_data[id_genome]["id_genome_cluster"] = id_genome_cluster
            for line_no, line in enumerate(tqdm(f, f"Loading feature mapping with genome clusters: {feature_mapping}"), start=2):
                line = line.strip()
                if line:
                    id_gene, features, id_genome, id_genome_cluster = line.split("\t")
                    gene_to_data[id_gene]["features"] = parse_feature_collection(features, line_no=line_no, allow_empty=True)
                    gene_to_data[id_gene]["id_genome"] = id_genome
                    gene_to_data[id_gene]["id_genome_cluster"] = id_genome_cluster
                    genome_to_data[id_genome]["id_genome_cluster"] = id_genome_cluster
        config["contains_genome_cluster_mapping"] = contains_genome_cluster_mapping
    for id_gene, data in gene_to_data.items():
        features_from_data.update(data["features"])
    genes_from_feature_mapping = set(gene_to_data.keys())
    genomes_from_feature_mapping = set(genome_to_data.keys())
    if genes_from_fasta != genes_from_feature_mapping:
        A_exclusive = genes_from_fasta - genes_from_feature_mapping
        B_exclusive = genes_from_feature_mapping - genes_from_fasta
        msg = "--fasta must contain same genes in --feature_mapping"
        if A_exclusive:
            msg += f"\nN={len(A_exclusive)} genes in --fasta not in --feature_mapping"
        if B_exclusive:
            msg += f"\nN={len(B_exclusive)} genes in --feature_mapping not in --fasta"
        logger.critical(msg); raise IndexError(msg)
    n_annotated_genes = sum(1 for data in gene_to_data.values() if data["features"])
    n_unannotated_genes = len(gene_to_data) - n_annotated_genes
    config["number_of_genes"] = len(genes_from_feature_mapping)
    config["number_of_annotated_genes"] = n_annotated_genes
    config["number_of_unannotated_genes"] = n_unannotated_genes
    config["cds_indexing_mode"] = "all_cds" if n_unannotated_genes > 0 else "annotated_only"
    config["number_of_features"] = len(features_from_data)
    config["feature_type_is_kegg_ortholog"] = bool(features_from_data)
    for id_feature in features_from_data:
        if not (id_feature.startswith("K") and len(id_feature)==6 and id_feature[1:].isnumeric()):
            config["feature_type_is_kegg_ortholog"] = False
    genomes_with_filepaths = set()
    if genomes is not None:
        with open_file_reader(genomes) as f:
            for line in tqdm(f, f"Loading genomes: {genomes}"):
                line = line.strip()
                if line:
                    id_genome, filepath = line.split("\t")
                    genome_to_data[id_genome]["filepath"] = filepath
                    genomes_with_filepaths.add(id_genome)
        if genomes_from_feature_mapping != genomes_with_filepaths:
            A_exclusive = genomes_from_feature_mapping - genomes_with_filepaths
            B_exclusive = genomes_with_filepaths - genomes_from_feature_mapping
            logger.warn(f"--feature_mapping and --genomes genome sets are different (A_exclusive={len(A_exclusive)}, B_exclusive={len(B_exclusive)})")
        config["contains_genome_filepaths"] = True
    config["number_of_genomes"] = len(genomes_with_filepaths)
    config["timestamp"] = get_timestamp()
    return config, gene_to_data, genome_to_data

def update_genome_database_with_fasta_filepaths_and_check_inputs(index_directory, genomes, logger, config, *, enforce_genome_match: bool = True):
    gene_to_data = read_pickle(os.path.join(index_directory, "database", "gene_to_data.pkl.gz"))
    genome_to_data = read_pickle(os.path.join(index_directory, "database", "genome_to_data.pkl.gz"))
    genomes_from_feature_mapping = set(genome_to_data.keys())
    genomes_with_filepaths = set()
    updated_filepaths = {}
    with open_file_reader(genomes) as f:
        for line in tqdm(f, f"Loading genomes: {genomes}"):
            line = line.strip()
            if line:
                id_genome, filepath = line.split("\t")
                updated_filepaths[id_genome] = filepath
                genomes_with_filepaths.add(id_genome)
    if genomes_from_feature_mapping != genomes_with_filepaths:
        A_exclusive = sorted(genomes_from_feature_mapping - genomes_with_filepaths)
        B_exclusive = sorted(genomes_with_filepaths - genomes_from_feature_mapping)
        msg = (
            f"--feature_mapping and --genomes genome sets differ "
            f"(index_only={len(A_exclusive)}, genomes_only={len(B_exclusive)})"
        )
        if enforce_genome_match:
            logger.critical(msg)
            raise ValueError(msg)
        logger.warning(msg)
    for id_genome, filepath in updated_filepaths.items():
        if id_genome not in genome_to_data:
            genome_to_data[id_genome] = {"id_genome_cluster": None}
        genome_to_data[id_genome]["filepath"] = filepath
    config["contains_genome_filepaths"] = True
    config["timestamp"] = get_timestamp()
    return config, gene_to_data, genome_to_data

def load_pathway_database_and_check_inputs(index_directory, gene_to_data, logger, config):
    from tethys.pathway_ebi import (
        EBI_ENGINE_NAME,
        MODULES_TABLE_FILENAME,
        get_ebi_engine_version,
        load_ko_to_modules,
    )

    modules_table_path = os.path.join(index_directory, "database", MODULES_TABLE_FILENAME)
    module_to_kos, ko_to_modules = load_ko_to_modules(modules_table_path)
    features_from_data = set()
    for id_gene, data in gene_to_data.items():
        features_from_data.update(data["features"])
    features_from_pathways = set(ko_to_modules.keys())
    overlapping = features_from_data & features_from_pathways
    if overlapping:
        config["pathway_engine"] = EBI_ENGINE_NAME
        config["pathway_engine_version"] = get_ebi_engine_version()
        config["number_of_modules"] = len(module_to_kos)
        config["number_of_features_in_pathways"] = len(features_from_pathways)
        config["number_of_features_overlapping_in_pathways"] = len(overlapping)
    else:
        raise IndexError("No overlapping features between feature mapping and pathway DB")
    config["timestamp"] = get_timestamp()
    return config, module_to_kos

def check_salmon_index(salmon_index_directory, logger):
    expected = list(SALMON_INDEX_REQUIRED_FILES)
    missing, empty = [], []
    if os.path.exists(salmon_index_directory):
        from pyexeggutor import get_file_size
        for fn in expected:
            fp = os.path.join(salmon_index_directory, fn)
            if not os.path.exists(fp): missing.append(fp)
            sz = get_file_size(fp); logger.info(f"[salmon_index] {fp} ({format_bytes(sz)})")
            if sz < 1: empty.append(fp)
        if missing: raise FileNotFoundError(f"Salmon index missing: {missing}")
        if empty:   raise EmptyDataError(f"Salmon index has empty files: {empty}")
    else:
        raise FileNotFoundError(f"Salmon index does not exist: {salmon_index_directory}")

def run_salmon_indexer(logger, log_directory, salmon_executable, n_jobs, fasta, index_directory, index_options):
    cmd = RunShellCommand(command=[salmon_executable,'index','--keepDuplicates','--threads',n_jobs,'--transcripts',fasta,'--index',os.path.join(index_directory,'salmon_index'),index_options], name='salmon_indexer')
    logger.info(f"[{cmd.name}] running command: {cmd.command}"); cmd.run(); cmd.dump(log_directory); cmd.check_status(); return cmd

def run_sylph_genomes_sketcher(logger, log_directory, sylph_executable, n_jobs, genome_filepaths, index_directory, k, minimum_spacing, subsampling_rate, sylph_sketch_options):
    cmd = RunShellCommand(command=[sylph_executable,'sketch','-t',n_jobs,'--gl',genome_filepaths,'-o',os.path.join(index_directory,'database','genomes'),'-k',k,'--min-spacing',minimum_spacing,'-c',subsampling_rate,sylph_sketch_options], name='sylph_genomes_sketcher')
    logger.info(f"[{cmd.name}] running command: {cmd.command}"); cmd.run(); cmd.dump(log_directory); cmd.check_status(); return cmd

def run_kegg_pathway_downloader(logger, log_directory, pathway_database_downloader_executable,  index_directory, no_intermediate_files):
    cmd = RunShellCommand(command=[pathway_database_downloader_executable,'--download','--force','--no_intermediate_files' if no_intermediate_files else '', '--database', os.path.join(index_directory,'database','pathway_to_data.pkl.gz')], name='kegg_pathway_downloader')
    logger.info(f"[{cmd.name}] running command: {cmd.command}"); cmd.run(); cmd.dump(log_directory); cmd.check_status(); return cmd
