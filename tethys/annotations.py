#!/usr/bin/env python3
"""Shared functional annotation parsers, protein clustering helpers, and DB provenance utilities."""

from __future__ import annotations

import gzip
import hashlib
import re
import shlex
import sqlite3
import sys
from collections import defaultdict
from pathlib import Path
from typing import Any, Iterator


KO_PATTERN = re.compile(r"^K[0-9]{5}$")
EMAPPER_VERSION_RE = re.compile(r"emapper-[0-9A-Za-z._-]+")

_EMPTY_KO_TOKENS = frozenset({"", "-", "na", "nan", "none"})
_EGGNOG_QUERY_HEADERS = frozenset({"query", "query_name", "id_gene"})
_PYKOFAM_HEADER_FIRST = frozenset({"id_gene", "gene", "query", "target"})

# Safe tuning options allowed in --eggnog_extra_args (never override I/O, DB, mode, CPUs, or comments)
_EGGNOG_VALUE_FLAGS = frozenset(
    {
        "--sensmode",
        "--evalue",
        "--score",
        "--pident",
        "--query_cover",
        "--subject_cover",
        "--tax_scope",
        "--tax_scope_mode",
        "--go_evidence",
        "--block_size",
        "--index_chunks",
        "--seed_ortholog_evalue",
        "--seed_ortholog_score",
        "--target_orthologs",
        "--target_taxa",
        "--pfam_realign",
        "--hmm_maxhits",
        "--hmm_evalue",
        "--hmm_score",
        "--hmm_qcov",
        "--dmnd_iterate",
    }
)
_EGGNOG_BOOL_FLAGS = frozenset(
    {
        "--report_orthologs",
        "--report_no_hits",
        "--excel",
    }
)
_SHELL_META_CHARS = set(";|&$`><\n\r")


def is_gzip_file(filepath: Path | str) -> bool:
    """Detect gzip compression by magic bytes (safe even when filenames are renamed by staging)."""
    with open(filepath, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def open_text_maybe_gz(filepath: Path | str):
    if is_gzip_file(filepath):
        return gzip.open(filepath, "rt", encoding="utf-8")
    return open(filepath, "r", encoding="utf-8")


def normalize_ko_field(raw: str) -> tuple[list[str], int]:
    """Normalize a comma-separated KEGG_ko field into sorted ASCII K[0-9]{5} tokens."""
    text = raw.strip()
    if text.lower() in _EMPTY_KO_TOKENS:
        return [], 0

    valid: set[str] = set()
    dropped = 0
    for part in text.split(","):
        tok = part.strip()
        if not tok or tok.lower() in _EMPTY_KO_TOKENS:
            continue
        if len(tok) >= 3 and tok[:3].lower() == "ko:":
            tok = tok[3:].strip()
        if KO_PATTERN.fullmatch(tok):
            valid.add(tok)
        else:
            dropped += 1
    return sorted(valid), dropped


def _detect_eggnog_header(fields: list[str]) -> tuple[int, int] | None:
    if len(fields) < 2:
        return None
    normalized_cols = [c.strip().lstrip("#").lower() for c in fields]
    q_indices = [i for i, c in enumerate(normalized_cols) if c in _EGGNOG_QUERY_HEADERS]
    k_indices = [i for i, c in enumerate(normalized_cols) if c == "kegg_ko"]
    if len(q_indices) > 1 or len(k_indices) > 1:
        raise ValueError(f"Ambiguous duplicate header columns in eggNOG header: {fields}")
    if len(q_indices) == 1 and len(k_indices) == 1:
        return q_indices[0], k_indices[0]
    return None


def parse_eggnog_annotations(filepath: Path | str) -> tuple[dict[str, set[str]], dict[str, Any]]:
    """Parse eggNOG-mapper v2.0.x / v2.1.x annotation TSV[.gz] into gene -> {KO}."""
    gene_to_kos: dict[str, set[str]] = defaultdict(set)
    query_col: int | None = None
    ko_col: int | None = None
    detected_version: str | None = None
    rows_parsed = 0
    dropped_invalid = 0

    with open_text_maybe_gz(filepath) as handle:
        for line_no, raw_line in enumerate(handle, start=1):
            line = raw_line.rstrip("\r\n")
            if not line.strip():
                continue

            if line.startswith("#") and detected_version is None:
                m = EMAPPER_VERSION_RE.search(line)
                if m:
                    detected_version = m.group(0)

            fields = line.split("\t")
            if query_col is None:
                if line.startswith("##"):
                    continue
                hdr = _detect_eggnog_header(fields)
                if hdr is not None:
                    query_col, ko_col = hdr
                    continue
                if line.startswith("#"):
                    continue
                raise ValueError(
                    f"Missing required eggNOG header (#query / query_name and KEGG_ko) in {filepath} "
                    f"before data line {line_no}: {line[:120]!r}"
                )

            # Reject repeated or changed schema headers anywhere in the body (commented or uncommented)
            if line.startswith("#"):
                if not line.startswith("##") and _detect_eggnog_header(fields) is not None:
                    raise ValueError(
                        f"Repeated eggNOG header detected at line {line_no} in {filepath}; "
                        "concatenate inputs with one schema instead of stacking raw headers"
                    )
                continue
            if _detect_eggnog_header(fields) is not None:
                raise ValueError(
                    f"Repeated or changed eggNOG schema header detected at line {line_no} in {filepath}"
                )

            assert ko_col is not None
            required_len = max(query_col, ko_col) + 1
            if len(fields) < required_len:
                raise ValueError(
                    f"Truncated eggNOG annotation row at line {line_no} in {filepath}: "
                    f"expected at least {required_len} tab-separated columns, got {len(fields)}"
                )

            gene_id = fields[query_col].strip()
            if not gene_id:
                raise ValueError(f"Empty query ID at line {line_no} in {filepath}")
            rows_parsed += 1
            kos, dropped = normalize_ko_field(fields[ko_col])
            dropped_invalid += dropped
            if kos:
                gene_to_kos[gene_id].update(kos)

    if query_col is None:
        raise ValueError(f"Malformed or empty eggNOG file {filepath}: no valid header line found")

    if dropped_invalid > 0:
        sys.stderr.write(
            f"[tethys-annotations] WARNING: dropped {dropped_invalid} non-KO token(s) in {filepath}\n"
        )
        if not gene_to_kos:
            raise ValueError(
                f"Malformed eggNOG KEGG_ko values in {filepath}: dropped {dropped_invalid} invalid token(s) "
                "and recovered 0 valid K[0-9]{5} calls"
            )

    result = {g: set(ks) for g, ks in gene_to_kos.items()}
    stats = {
        "rows_parsed": rows_parsed,
        "genes_with_ko": len(result),
        "ko_pairs": sum(len(ks) for ks in result.values()),
        "dropped_invalid_tokens": dropped_invalid,
        "detected_tool_version": detected_version,
    }
    return result, stats


def parse_kofamscan_detail_tsv(filepath: Path | str) -> tuple[dict[str, set[str]], dict[str, Any]]:
    """Parse KOfamScan detail-tsv output (strictly starred '*' rows only)."""
    gene_to_kos: dict[str, set[str]] = defaultdict(set)
    rows_parsed = 0
    dropped_invalid = 0

    with open_text_maybe_gz(filepath) as handle:
        for line_no, raw_line in enumerate(handle, start=1):
            line = raw_line.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split("\t")
            if fields[0].strip() != "*":
                continue
            if len(fields) < 3:
                raise ValueError(
                    f"Truncated starred KOfamScan row at line {line_no} in {filepath}: {fields!r}"
                )
            gene_id = fields[1].strip()
            ko = fields[2].strip()
            if not gene_id:
                raise ValueError(f"Empty gene ID in starred KOfamScan row at line {line_no} in {filepath}")
            rows_parsed += 1
            if KO_PATTERN.fullmatch(ko):
                gene_to_kos[gene_id].add(ko)
            else:
                dropped_invalid += 1

    if dropped_invalid > 0:
        sys.stderr.write(
            f"[tethys-annotations] WARNING: dropped {dropped_invalid} non-KO token(s) in {filepath}\n"
        )
    result = {g: set(ks) for g, ks in gene_to_kos.items()}
    return result, {
        "rows_parsed": rows_parsed,
        "genes_with_ko": len(result),
        "ko_pairs": sum(len(ks) for ks in result.values()),
        "dropped_invalid_tokens": dropped_invalid,
        "detected_tool_version": None,
    }


def parse_pykofamsearch_tsv(filepath: Path | str) -> tuple[dict[str, set[str]], dict[str, Any]]:
    """Parse PyKOfamSearch output TSV (headerless or headered, col 0=gene, col 1=KO)."""
    gene_to_kos: dict[str, set[str]] = defaultdict(set)
    rows_parsed = 0
    dropped_invalid = 0
    header_checked = False

    with open_text_maybe_gz(filepath) as handle:
        for line_no, raw_line in enumerate(handle, start=1):
            line = raw_line.rstrip("\r\n")
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 2:
                raise ValueError(
                    f"Truncated PyKOfamSearch row at line {line_no} in {filepath}: {fields!r}"
                )
            if not header_checked:
                header_checked = True
                f0 = fields[0].strip().lower()
                f1 = fields[1].strip()
                # Check full header signature: col 1 must NOT be a real KO ID (avoids dropping gene named 'target')
                if f0 in _PYKOFAM_HEADER_FIRST and not KO_PATTERN.fullmatch(f1):
                    continue
            gene_id = fields[0].strip()
            ko = fields[1].strip()
            rows_parsed += 1
            if KO_PATTERN.fullmatch(ko):
                gene_to_kos[gene_id].add(ko)
            else:
                dropped_invalid += 1

    if dropped_invalid > 0:
        sys.stderr.write(
            f"[tethys-annotations] WARNING: dropped {dropped_invalid} non-KO token(s) in {filepath}\n"
        )
    result = {g: set(ks) for g, ks in gene_to_kos.items()}
    return result, {
        "rows_parsed": rows_parsed,
        "genes_with_ko": len(result),
        "ko_pairs": sum(len(ks) for ks in result.values()),
        "dropped_invalid_tokens": dropped_invalid,
        "detected_tool_version": None,
    }


def validate_eggnog_extra_args(extra_args: str | None) -> list[str]:
    """Validate and tokenize --eggnog_extra_args against a strict allowlist."""
    if not extra_args or not extra_args.strip():
        return []
    if any(ch in _SHELL_META_CHARS for ch in extra_args):
        raise ValueError(f"Unsafe shell metacharacter in --eggnog_extra_args: {extra_args!r}")

    tokens = shlex.split(extra_args)
    validated: list[str] = []
    idx = 0
    while idx < len(tokens):
        tok = tokens[idx]
        if "=" in tok and tok.startswith("--"):
            flag, val = tok.split("=", 1)
            if flag not in _EGGNOG_VALUE_FLAGS or not val:
                raise ValueError(f"Disallowed flag in --eggnog_extra_args: {tok!r}")
            validated.extend([flag, val])
            idx += 1
            continue
        if tok in _EGGNOG_BOOL_FLAGS:
            validated.append(tok)
            idx += 1
            continue
        if tok in _EGGNOG_VALUE_FLAGS:
            if idx + 1 >= len(tokens) or tokens[idx + 1].startswith("-"):
                raise ValueError(f"Flag {tok!r} in --eggnog_extra_args requires a value")
            validated.extend([tok, tokens[idx + 1]])
            idx += 2
            continue
        raise ValueError(f"Disallowed flag or argument in --eggnog_extra_args: {tok!r}")
    return validated


def compute_file_fingerprint(
    filepath: Path,
    *,
    full: bool = False,
    small_threshold: int = 64 * 1024 * 1024,
    slice_bytes: int = 1024 * 1024,
) -> tuple[str, str]:
    """Return (sha256_hex, mode) using full SHA-256 or deterministic sha256-fast-v1 sampling."""
    size = filepath.stat().st_size
    if full or size <= small_threshold:
        h = hashlib.sha256()
        with filepath.open("rb") as fh:
            for chunk in iter(lambda: fh.read(1024 * 1024), b""):
                h.update(chunk)
        return h.hexdigest(), "sha256"

    half = slice_bytes // 2
    mid_offset = max(0, (size // 2) - half)
    tail_offset = max(0, size - slice_bytes)
    h = hashlib.sha256()
    h.update(f"size={size}\n".encode("ascii"))
    with filepath.open("rb") as fh:
        fh.seek(0)
        h.update(fh.read(slice_bytes))
        fh.seek(mid_offset)
        h.update(fh.read(slice_bytes))
        fh.seek(tail_offset)
        h.update(fh.read(slice_bytes))
    return h.hexdigest(), "sha256-fast-v1"


def _read_eggnog_sqlite_version(db_path: Path) -> str:
    # Validate SQLite integrity (do not swallow corrupt SQLite files)
    conn = sqlite3.connect(f"file:{db_path}?mode=ro", uri=True)
    try:
        cur = conn.execute("SELECT name FROM sqlite_master WHERE type='table'")
        tables = {row[0].lower(): row[0] for row in cur.fetchall()}
        if "version" in tables:
            row = conn.execute(f'SELECT * FROM "{tables["version"]}" LIMIT 1').fetchone()
            if row and row[0]:
                return str(row[0]).strip()
    finally:
        conn.close()
    return "unknown"


def compute_db_provenance(
    db_dir: Path | str,
    *,
    backend: str,
    mode: str = "diamond",
    full_checksum: bool = False,
    tool_version: str | None = None,
) -> dict[str, Any]:
    """Validate an annotation DB directory read-only and return version + content checksum metadata."""
    root = Path(db_dir)
    if not root.is_dir():
        raise FileNotFoundError(f"Annotation database directory does not exist: {root}")

    if (root / ".stub").is_file():
        return {
            "backend": backend,
            "tool_version": tool_version or "stub",
            "db_version": "stub",
            "db_checksum": "stub",
            "db_checksum_mode": "stub",
        }

    if backend == "eggnog":
        eggnog_db = root / "eggnog.db"
        if not eggnog_db.is_file():
            raise FileNotFoundError(f"Missing eggNOG database file: {eggnog_db}")

        taxa_db = root / "eggnog.taxa.db"
        taxa_pkl = root / "eggnog.taxa.db.traverse.pkl"
        if not taxa_db.is_file() or not taxa_pkl.is_file():
            raise FileNotFoundError(
                f"Missing required eggNOG taxonomy files (eggnog.taxa.db and eggnog.taxa.db.traverse.pkl) in {root}"
            )

        required_files: list[Path] = [eggnog_db, taxa_db, taxa_pkl]
        if mode == "diamond":
            dmnd = root / "eggnog_proteins.dmnd"
            if not dmnd.is_file():
                raise FileNotFoundError(f"Missing eggNOG DIAMOND database: {dmnd}")
            required_files.append(dmnd)
        elif mode == "mmseqs":
            mm_base = root / "mmseqs" / "mmseqs.db"
            mm_files = [
                mm_base,
                root / "mmseqs" / "mmseqs.db.dbtype",
                root / "mmseqs" / "mmseqs.db.index",
                root / "mmseqs" / "mmseqs.db.lookup",
            ]
            missing = [str(p) for p in mm_files if not p.is_file()]
            if missing:
                raise FileNotFoundError(f"Missing eggNOG MMseqs database files: {', '.join(missing)}")
            required_files.extend(mm_files)
        else:
            raise ValueError(f"Unsupported eggNOG search mode: {mode!r}")

        db_version = _read_eggnog_sqlite_version(eggnog_db)
        if db_version == "unknown":
            for ver_name in ("version.txt", "RELEASE", "VERSION"):
                vp = root / ver_name
                if vp.is_file() and vp.read_text(encoding="utf-8").strip():
                    db_version = vp.read_text(encoding="utf-8").strip().splitlines()[0]
                    break

        combined = hashlib.sha256()
        used_fast = False
        for fpath in sorted(required_files, key=lambda p: p.relative_to(root).as_posix()):
            rel = fpath.relative_to(root).as_posix()
            digest, fmode = compute_file_fingerprint(fpath, full=full_checksum)
            if fmode != "sha256":
                used_fast = True
            combined.update(f"{rel}\t{fpath.stat().st_size}\t{fmode}\t{digest}\n".encode("utf-8"))

        return {
            "backend": "eggnog",
            "mode": mode,
            "tool_version": tool_version or "unknown",
            "db_version": db_version,
            "db_checksum": f"{'sha256-fast-v1' if used_fast else 'sha256'}:{combined.hexdigest()}",
            "db_checksum_mode": "sha256-fast-v1" if used_fast else "sha256",
        }

    if backend in {"kofamscan", "pykofamsearch"}:
        ko_list = root / "ko_list"
        profiles_dir = root / "profiles"
        if not ko_list.is_file() or ko_list.stat().st_size == 0 or not profiles_dir.is_dir():
            raise FileNotFoundError(f"Missing or empty KOfam ko_list or profiles/ in {root}")
        ko_digest, _ = compute_file_fingerprint(ko_list, full=True)
        used_fast = False
        ko_rows = 0
        with ko_list.open("r", encoding="utf-8", errors="replace") as fh:
            for idx, line in enumerate(fh):
                if idx > 0 and line.strip():
                    ko_rows += 1

        hmm_paths = sorted(
            (p for p in profiles_dir.rglob("*.hmm") if p.is_file()),
            key=lambda p: p.relative_to(root).as_posix(),
        )
        total_hmm_bytes = sum(p.stat().st_size for p in hmm_paths)
        combined = hashlib.sha256()
        combined.update(f"ko_list\t{ko_list.stat().st_size}\tsha256\t{ko_digest}\n".encode("utf-8"))
        # Hash actual HMM bytes (full SHA-256 when full_checksum or total <= 64 MiB; deterministic sampled subset otherwise)
        if full_checksum or total_hmm_bytes <= 64 * 1024 * 1024:
            for p in hmm_paths:
                rel = p.relative_to(root).as_posix()
                h_dig, _ = compute_file_fingerprint(p, full=True)
                combined.update(f"{rel}\t{p.stat().st_size}\tsha256\t{h_dig}\n".encode("utf-8"))
        else:
            used_fast = True
            step = max(1, len(hmm_paths) // 64)
            sample_idx = set(range(0, len(hmm_paths), step)) | {0, len(hmm_paths) // 2, len(hmm_paths) - 1}
            for idx, p in enumerate(hmm_paths):
                rel = p.relative_to(root).as_posix()
                if idx in sample_idx:
                    h_dig, _ = compute_file_fingerprint(p, full=True)
                    combined.update(f"{rel}\t{p.stat().st_size}\tsha256-sample\t{h_dig}\n".encode("utf-8"))
                else:
                    combined.update(f"{rel}\t{p.stat().st_size}\n".encode("utf-8"))

        checksum_mode = "sha256-fast-v1" if used_fast else "sha256"
        return {
            "backend": backend,
            "tool_version": tool_version or "unknown",
            "db_version": f"ko_list:{ko_rows}-hmms:{len(hmm_paths)}-{ko_digest[:12]}",
            "db_checksum": f"{checksum_mode}:{combined.hexdigest()}",
            "db_checksum_mode": checksum_mode,
        }

    raise ValueError(f"Unsupported annotation backend: {backend!r}")


def iter_fasta_records(filepath: Path | str) -> Iterator[tuple[str, str]]:
    """Stream (first_header_token, non_empty_sequence) pairs from a FASTA[.gz] file."""
    path = Path(filepath)
    if path.stat().st_size == 0:
        return
    header: str | None = None
    chunks: list[str] = []
    with open_text_maybe_gz(path) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    seq = "".join(chunks)
                    if not seq:
                        raise ValueError(f"Empty FASTA sequence for record '{header}' in {path}")
                    yield header, seq
                token = line[1:].strip().split()[0] if line[1:].strip() else ""
                if not token:
                    raise ValueError(f"Empty FASTA sequence ID in {path}")
                header = token
                chunks = []
            else:
                if header is None:
                    raise ValueError(f"FASTA sequence data before header in {path}")
                chunks.append(line)
    if header is not None:
        seq = "".join(chunks)
        if not seq:
            raise ValueError(f"Empty FASTA sequence for record '{header}' in {path}")
        yield header, seq


def normalize_protein_sequence(seq: str) -> str:
    """Normalize protein sequence identically across arms by stripping trailing '*' stop symbols."""
    norm = seq.strip().rstrip("*").upper()
    if not norm:
        raise ValueError(f"Protein sequence contains no residues after stop normalization: {seq!r}")
    return norm


def collect_gene_inventory(
    faa_files: list[Path | str],
    *,
    include_sequences: bool = True,
) -> tuple[dict[str, str], dict[str, str]]:
    """Read sorted per-genome .faa files, rejecting intra- and cross-genome duplicate gene IDs."""
    gene_to_genome: dict[str, str] = {}
    gene_to_seq: dict[str, str] = {}

    paths = sorted((Path(p) for p in faa_files), key=lambda p: p.name)
    for faa_path in paths:
        genome_id = faa_path.stem
        for gene_id, raw_seq in iter_fasta_records(faa_path):
            if gene_id in gene_to_genome:
                prev_genome = gene_to_genome[gene_id]
                if prev_genome == genome_id:
                    raise ValueError(
                        f"Duplicate gene ID '{gene_id}' within genome '{genome_id}' ({faa_path.name})"
                    )
                raise ValueError(
                    f"Duplicate gene ID '{gene_id}' across genomes '{prev_genome}' and '{genome_id}'"
                )
            gene_to_genome[gene_id] = genome_id
            if include_sequences:
                gene_to_seq[gene_id] = normalize_protein_sequence(raw_seq)

    return gene_to_genome, gene_to_seq


def cluster_proteins_exact(gene_to_seq: dict[str, str]) -> tuple[dict[str, str], dict[str, list[str]]]:
    """Lossless exact amino-acid deduplication (grouped by actual residue string) with deterministic reps."""
    seq_to_members: dict[str, list[str]] = defaultdict(list)
    for gene_id in sorted(gene_to_seq.keys()):
        seq_to_members[gene_to_seq[gene_id]].append(gene_id)

    rep_to_seq: dict[str, str] = {}
    rep_to_members: dict[str, list[str]] = {}
    for members in sorted(seq_to_members.values(), key=lambda m: m[0]):
        rep = members[0]
        rep_to_seq[rep] = gene_to_seq[rep]
        rep_to_members[rep] = members

    return rep_to_seq, rep_to_members


def propagate_cluster_annotations(
    rep_to_kos: dict[str, set[str]],
    rep_to_members: dict[str, list[str]],
    gene_inventory: set[str],
) -> dict[str, set[str]]:
    """Validate total cluster partition and expand representative KO sets to all member genes."""
    covered: set[str] = set()
    for rep, members in rep_to_members.items():
        if rep not in members:
            raise ValueError(f"Protein cluster map missing self-membership for representative '{rep}'")
        for member in members:
            if member in covered:
                raise ValueError(f"Protein '{member}' appears in multiple clusters")
            covered.add(member)

    if covered != gene_inventory:
        missing = sorted(gene_inventory - covered)
        extra = sorted(covered - gene_inventory)
        raise ValueError(
            f"Protein cluster partition mismatch against gene inventory "
            f"(missing={len(missing)} e.g. {missing[:3]}, extra={len(extra)} e.g. {extra[:3]})"
        )

    foreign_hits = sorted(set(rep_to_kos.keys()) - set(rep_to_members.keys()))
    if foreign_hits:
        raise ValueError(
            f"Foreign annotation hit IDs not found among cluster representatives: {', '.join(foreign_hits[:10])}"
        )

    expanded: dict[str, set[str]] = {}
    for rep, kos in rep_to_kos.items():
        if not kos:
            continue
        for member in rep_to_members[rep]:
            expanded[member] = set(kos)
    return expanded
