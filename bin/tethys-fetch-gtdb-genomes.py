#!/usr/bin/env python3
"""Fetch selected GTDB/NCBI genome assemblies from local mirrors, cache, or controlled HTTP sources."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import re
import sys
import time
import urllib.error
import urllib.request
import uuid
import zipfile
from collections import defaultdict
from pathlib import Path
from typing import Any

from tethys.annotations import open_text_maybe_gz


NCBI_DATASETS_URL = (
    "https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/{acc}/download"
    "?include_annotation_type=GENOME_FASTA"
)
ACCESSION_RE = re.compile(r"(?<![A-Za-z0-9])(?:(?:RS|GB)_)?(GC[AF]_[0-9]{9}\.[0-9]+)(?![A-Za-z0-9])")
_IUPAC_DNA_LINE_RE = re.compile(r"^[ACGTRYSWKMBDHVNacgtryswkmbdhvn]+$")
_SHA256_RE = re.compile(r"^[0-9a-fA-F]{64}$")
_FASTA_EXTS = (".fna", ".fa", ".fasta", ".fna.gz", ".fa.gz", ".fasta.gz")
_EXCLUDED_FASTA_SUBSTRS = ("cds_from_genomic", "rna_from_genomic")


class MissingResourceError(Exception):
    """Raised when a requested accession cannot be located or downloaded (skippable with --no_fail_on_missing)."""


class IntegrityError(Exception):
    """Raised on checksum, FASTA, ZIP, or mirror ambiguity errors (always fatal)."""


def _extract_unique_accession(text: str) -> str | None:
    matches = sorted(set(ACCESSION_RE.findall(text)))
    return matches[0] if len(matches) == 1 else None


def _index_local_assemblies(root: Path | None) -> dict[str, list[Path]]:
    """Walk a local mirror or cache directory once and index genomic FASTAs by exact unique accession."""
    index: dict[str, list[Path]] = defaultdict(list)
    if not root or not root.is_dir():
        return index
    for path in sorted(root.rglob("*")):
        if not path.is_file() or path.name.startswith("."):
            continue
        lname = path.name.lower()
        if not lname.endswith(_FASTA_EXTS):
            continue
        if any(sub in lname for sub in _EXCLUDED_FASTA_SUBSTRS):
            continue
        rel = path.relative_to(root).as_posix()
        path_accs = sorted(set(ACCESSION_RE.findall(rel)))
        if len(path_accs) > 1:
            raise IntegrityError(
                f"Contradictory multiple accessions {path_accs} in local assembly path '{rel}'"
            )
        if len(path_accs) == 1:
            index[path_accs[0]].append(path)
    return index


def _lookup_local_assembly(index: dict[str, list[Path]], acc: str, label: str) -> Path | None:
    matches = index.get(acc, [])
    if len(matches) > 1:
        raise IntegrityError(
            f"Ambiguous multiple {label} assembly files match accession '{acc}': "
            f"{', '.join(str(m) for m in matches[:5])}"
        )
    return matches[0] if len(matches) == 1 else None


def _validate_nucleotide_fasta(data: bytes, acc: str) -> None:
    try:
        text = data.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise IntegrityError(f"Retrieved assembly for '{acc}' is not valid UTF-8 FASTA") from exc

    records = 0
    current_id: str | None = None
    current_bases = 0
    for line_no, raw in enumerate(text.splitlines(), start=1):
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            if current_id is not None and current_bases == 0:
                raise IntegrityError(f"Empty FASTA record '{current_id}' in retrieved assembly for '{acc}'")
            header_tok = line[1:].strip().split()
            if not header_tok:
                raise IntegrityError(f"Empty FASTA header at line {line_no} in retrieved assembly for '{acc}'")
            if acc:
                hdr_accs = sorted(set(ACCESSION_RE.findall(line[1:])))
                foreign_hdr = [a for a in hdr_accs if a != acc]
                if foreign_hdr:
                    raise IntegrityError(
                        f"Retrieved FASTA for '{acc}' contains conflicting assembly accession(s) "
                        f"{foreign_hdr} in header at line {line_no}"
                    )
            current_id = header_tok[0]
            current_bases = 0
            records += 1
        else:
            if current_id is None:
                raise IntegrityError(f"Retrieved file for '{acc}' does not start with a FASTA '>' header")
            compact = "".join(line.split())
            if not _IUPAC_DNA_LINE_RE.match(compact):
                raise IntegrityError(
                    f"Non-IUPAC nucleotide characters at line {line_no} in retrieved FASTA for '{acc}' "
                    f"(protein or corrupt payload rejected)"
                )
            current_bases += len(compact)

    if records == 0 or current_id is None or current_bases == 0:
        raise IntegrityError(f"Retrieved FASTA for '{acc}' contains no non-empty nucleotide records")


def _read_and_validate_fasta(raw_bytes: bytes, *, is_gz: bool = False, is_zip: bool = False, acc: str = "") -> bytes:
    if is_zip:
        try:
            with zipfile.ZipFile(io.BytesIO(raw_bytes)) as zf:
                fna_members = []
                for name in sorted(zf.namelist()):
                    base = Path(name).name
                    lbase = base.lower()
                    if not lbase.endswith((".fna", ".fa", ".fasta")):
                        continue
                    if any(sub in lbase for sub in _EXCLUDED_FASTA_SUBSTRS):
                        continue
                    if acc:
                        path_accs = set(ACCESSION_RE.findall(name))
                        base_accs = set(ACCESSION_RE.findall(base))
                        if path_accs != {acc} or base_accs != {acc}:
                            if acc in base_accs and path_accs != {acc}:
                                raise IntegrityError(
                                    f"ZIP member '{name}' contains contradictory accessions {sorted(path_accs)} "
                                    f"for requested '{acc}'"
                                )
                            continue
                    fna_members.append(name)
                if not fna_members:
                    raise IntegrityError(
                        f"ZIP archive for '{acc}' did not contain a genomic FASTA matching exact accession '{acc}'"
                    )
                if len(fna_members) > 1:
                    raise IntegrityError(
                        f"ZIP archive for '{acc}' contained multiple ambiguous genomic FASTAs: {fna_members}"
                    )
                data = zf.read(fna_members[0])
        except zipfile.BadZipFile as exc:
            raise IntegrityError(f"Corrupt ZIP archive retrieved for '{acc}'") from exc
    elif is_gz or raw_bytes[:2] == b"\x1f\x8b":
        try:
            data = gzip.decompress(raw_bytes)
        except (gzip.BadGzipFile, EOFError, OSError) as exc:
            raise IntegrityError(f"Corrupt gzip payload retrieved for '{acc}'") from exc
    else:
        data = raw_bytes

    _validate_nucleotide_fasta(data, acc)
    return data


def _download_with_retries(url: str, *, retries: int = 3, timeout: int = 60) -> bytes:
    delay = 1.0
    last_err: Exception | None = None
    for attempt in range(1, retries + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "tethys-nf/1.1.0"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, OSError) as exc:
            last_err = exc
            if isinstance(exc, urllib.error.HTTPError) and exc.code == 404:
                raise MissingResourceError(f"HTTP 404 for {url}") from exc
            if attempt < retries:
                time.sleep(delay)
                delay = min(delay * 2.0, 10.0)
    assert last_err is not None
    raise MissingResourceError(f"Failed downloading {url}: {last_err}") from last_err


def _fetch_remote(acc: str, *, fetch_source: str, mirror_url: str | None) -> bytes:
    if fetch_source == "local_then_mirror":
        if not mirror_url:
            raise ValueError("--mirror_url is required for --fetch_source local_then_mirror")
        base = mirror_url.rstrip("/")
        candidates = [
            (f"{base}/{acc}.fna.gz", True, False),
            (f"{base}/{acc}_genomic.fna.gz", True, False),
            (f"{base}/{acc}.fna", False, False),
            (f"{base}/{acc}.zip", False, True),
        ]
        last_exc: Exception | None = None
        for url, is_gz, is_zip in candidates:
            try:
                raw = _download_with_retries(url)
            except MissingResourceError as exc:
                last_exc = exc
                continue
            return _read_and_validate_fasta(raw, is_gz=is_gz, is_zip=is_zip, acc=acc)
        raise MissingResourceError(f"Accession '{acc}' not found on mirror {base}: {last_exc}")

    if fetch_source == "local_then_ncbi":
        url = NCBI_DATASETS_URL.format(acc=acc)
        raw = _download_with_retries(url)
        return _read_and_validate_fasta(raw, is_zip=True, acc=acc)

    if fetch_source == "gtdb_ftp":
        if not mirror_url:
            raise ValueError(
                "GTDB FTP distributes species-representative release tarballs rather than per-accession FASTA files; "
                "use --gtdb_fetch_source local_then_ncbi, extract the GTDB tarball into --gtdb_genomes_dir with "
                "--gtdb_fetch_source local_only, or supply a per-accession --gtdb_mirror_url."
            )
        base = mirror_url.rstrip("/")
        prefix, rest = acc.split("_", 1)
        d = rest.split(".", 1)[0]
        gtdb_tag = "RS_" if prefix == "GCF" else "GB_"
        candidates = [
            f"{base}/{prefix}/{d[0:3]}/{d[3:6]}/{d[6:9]}/{gtdb_tag}{acc}_genomic.fna.gz",
            f"{base}/{acc}_genomic.fna.gz",
            f"{base}/{acc}.fna.gz",
        ]
        last_exc = None
        for url in candidates:
            try:
                raw = _download_with_retries(url)
            except MissingResourceError as exc:
                last_exc = exc
                continue
            return _read_and_validate_fasta(raw, is_gz=True, acc=acc)
        raise MissingResourceError(f"Accession '{acc}' not found on GTDB mirror {base}: {last_exc}")

    raise ValueError(f"Unsupported fetch_source: {fetch_source!r}")


def _load_checksums(path: Path) -> dict[str, str]:
    out: dict[str, str] = {}
    with open_text_maybe_gz(path) as fh:
        for line_no, raw in enumerate(fh, start=1):
            line = raw.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if line_no == 1 and parts[0].strip().lower() in {"accession", "ncbi_accession"}:
                continue
            if len(parts) < 2:
                raise IntegrityError(f"Malformed checksum manifest row at line {line_no} in {path}: {raw!r}")
            raw_acc = parts[0].strip()
            digest = parts[1].strip().lower()
            acc = _extract_unique_accession(raw_acc)
            if acc is None:
                raise IntegrityError(
                    f"Invalid accession '{raw_acc}' at line {line_no} in checksum manifest {path}"
                )
            if not _SHA256_RE.match(digest):
                raise IntegrityError(
                    f"Invalid SHA-256 digest '{digest}' for '{acc}' at line {line_no} in checksum manifest {path}"
                )
            if acc in out and out[acc] != digest:
                raise IntegrityError(
                    f"Conflicting SHA-256 entries for '{acc}' in checksum manifest {path}: {out[acc]} vs {digest}"
                )
            out[acc] = digest
    return out


def _atomic_cache_write(cache_dir: Path, acc: str, fasta_bytes: bytes) -> None:
    cache_dir.mkdir(parents=True, exist_ok=True)
    dst = cache_dir / f"{acc}.fna.gz"
    tmp = cache_dir / f".{acc}.{os.getpid()}.{uuid.uuid4().hex}.tmp.gz"
    try:
        gz_bytes = gzip.compress(fasta_bytes, mtime=0)
        tmp.write_bytes(gz_bytes)
        gz_sha = hashlib.sha256(gz_bytes).hexdigest()
        os.replace(tmp, dst)
        # Record the exact gzip digest written by Tethys so unchanged -resume stays cached
        # while any external modification to a cached assembly invalidates FETCH_GTDB_GENOMES.
        origin_path = cache_dir / ".tethys_cache_origin.json"
        origin_map: dict[str, str] = {}
        if origin_path.is_file():
            try:
                loaded = json.loads(origin_path.read_text(encoding="utf-8"))
                if isinstance(loaded, dict):
                    origin_map = {str(k): str(v) for k, v in loaded.items()}
            except Exception:
                origin_map = {}
        origin_map[dst.name] = gz_sha
        origin_tmp = cache_dir / f".tethys_cache_origin.{os.getpid()}.{uuid.uuid4().hex}.tmp"
        origin_tmp.write_text(json.dumps(origin_map, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        os.replace(origin_tmp, origin_path)
    except Exception:
        if tmp.exists():
            try:
                tmp.unlink()
            except OSError:
                pass
        raise


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Retrieve selected GTDB/NCBI assemblies into uncompressed FASTAs and emit prefilter_metadata.json."
    )
    parser.add_argument("--selected_accessions", required=True, help="selected_accessions.tsv from collect step")
    parser.add_argument("--selection_stats", type=str, default=None, help="Optional selection_stats.json")
    parser.add_argument("--inspect_json", type=str, default=None, help="Optional sylph inspect metadata JSON")
    parser.add_argument("--gtdb_genomes_dir", type=str, default=None, help="Local GTDB/NCBI assembly mirror")
    parser.add_argument("--cache_dir", type=str, default=None, help="Writable local cache directory")
    parser.add_argument(
        "--fetch_source",
        choices=("local_then_ncbi", "local_only", "local_then_mirror", "gtdb_ftp"),
        default="local_then_ncbi",
    )
    parser.add_argument("--mirror_url", type=str, default=None, help="Base URL for mirror/GTDB FTP")
    parser.add_argument("--checksum_manifest", type=str, default=None, help="Optional TSV (accession\\tsha256)")
    parser.add_argument("--min_kmers", type=int, default=50, help="Effective Sylph --min-number-kmers for provenance")
    parser.add_argument("--min_count_correct", type=int, default=3, help="Effective Sylph --min-count-correct for provenance")
    parser.add_argument("--sylph_options", type=str, default="", help="Effective --prefilter_sylph_options for provenance")
    parser.add_argument("--no_fail_on_missing", action="store_true", help="Log missing accessions instead of failing")
    parser.add_argument("--allow_empty", action="store_true", help="Allow 0 fetched genomes when fallback sources exist")
    parser.add_argument("-o", "--outdir", required=True, help="Output directory")
    args = parser.parse_args(argv)

    accessions: list[str] = []
    with open(args.selected_accessions, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            acc = (row.get("accession") or "").strip()
            if acc:
                accessions.append(acc)

    checksums = _load_checksums(Path(args.checksum_manifest)) if args.checksum_manifest else None
    if checksums is not None and accessions:
        missing_cs = sorted(set(accessions) - set(checksums.keys()))
        if missing_cs:
            raise IntegrityError(
                f"SHA-256 checksum manifest '{args.checksum_manifest}' is missing entries for {len(missing_cs)} "
                f"selected accession(s) (e.g. {', '.join(missing_cs[:10])})"
            )

    mirror_dir = Path(args.gtdb_genomes_dir) if args.gtdb_genomes_dir else None
    cache_dir = Path(args.cache_dir) if args.cache_dir else None
    mirror_index = _index_local_assemblies(mirror_dir)
    cache_index = _index_local_assemblies(cache_dir)

    outdir = Path(args.outdir)
    genomes_out = outdir / "genomes"
    genomes_out.mkdir(parents=True, exist_ok=True)

    fetched_files: list[str] = []
    missing_rows: list[tuple[str, str]] = []
    reused_cache = 0
    reused_mirror = 0

    for acc in accessions:
        fasta_bytes: bytes | None = None
        source_used = ""
        try:
            local_hit = _lookup_local_assembly(mirror_index, acc, "local mirror")
            if local_hit is not None:
                fasta_bytes = _read_and_validate_fasta(local_hit.read_bytes(), is_gz=local_hit.name.endswith(".gz"), acc=acc)
                source_used = "local_mirror"
            else:
                cache_hit = _lookup_local_assembly(cache_index, acc, "cache")
                if cache_hit is not None:
                    fasta_bytes = _read_and_validate_fasta(cache_hit.read_bytes(), is_gz=cache_hit.name.endswith(".gz"), acc=acc)
                    source_used = "cache"
                elif args.fetch_source == "local_only":
                    raise MissingResourceError(f"Accession '{acc}' not found in local mirror or cache under local_only")
                else:
                    fasta_bytes = _fetch_remote(acc, fetch_source=args.fetch_source, mirror_url=args.mirror_url)
                    source_used = args.fetch_source
        except MissingResourceError as exc:
            if not args.no_fail_on_missing:
                raise
            missing_rows.append((acc, str(exc)))
            sys.stderr.write(f"[fetch-gtdb-genomes] WARNING: skipping missing accession '{acc}': {exc}\n")
            continue

        assert fasta_bytes is not None
        if checksums is not None:
            actual = hashlib.sha256(fasta_bytes).hexdigest().lower()
            if actual != checksums[acc]:
                raise IntegrityError(
                    f"SHA-256 mismatch for '{acc}': expected {checksums[acc]}, got {actual}"
                )

        dst = genomes_out / f"{acc}.fna"
        dst.write_bytes(fasta_bytes)
        if cache_dir and source_used not in {"cache", "local_mirror"}:
            _atomic_cache_write(cache_dir, acc, fasta_bytes)

        if source_used == "local_mirror":
            reused_mirror += 1
        elif source_used == "cache":
            reused_cache += 1
        fetched_files.append(f"genomes/{acc}.fna")

    if not fetched_files and not args.allow_empty and accessions:
        raise RuntimeError(f"Failed to retrieve any of {len(accessions)} selected GTDB accessions")

    with (outdir / "missing_accessions.tsv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["accession", "error"])
        for row in missing_rows:
            w.writerow(row)

    (outdir / "fetched_inventory.json").write_text(
        json.dumps({"genomes": fetched_files}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    sel_stats: dict[str, Any] = {}
    if args.selection_stats and Path(args.selection_stats).is_file():
        sel_stats = json.loads(Path(args.selection_stats).read_text(encoding="utf-8"))
    inspect_meta: dict[str, Any] = {}
    if args.inspect_json and Path(args.inspect_json).is_file():
        inspect_meta = json.loads(Path(args.inspect_json).read_text(encoding="utf-8"))

    metadata = {
        "enabled": True,
        "fetch_source": args.fetch_source,
        "n_samples_screened": sel_stats.get("n_samples_screened", 0),
        "n_species_detected": sel_stats.get("n_species_detected", 0),
        "strain_mode": sel_stats.get("strain_mode", "representatives"),
        "within_sample_collapse": sel_stats.get("within_sample_collapse", "sum_abundance_max_ani"),
        "truncated_by_max_species": sel_stats.get("truncated_by_max_species", False),
        "thresholds": {
            "min_ani": sel_stats.get("min_ani"),
            "min_kmers": args.min_kmers,
            "min_count_correct": args.min_count_correct,
            "min_abundance": sel_stats.get("min_abundance"),
            "min_samples": sel_stats.get("min_samples"),
            "max_species": sel_stats.get("max_species"),
            "max_strains_per_species": sel_stats.get("max_strains_per_species"),
            "min_completeness": sel_stats.get("min_completeness"),
            "max_contamination": sel_stats.get("max_contamination"),
            "fail_on_missing": not args.no_fail_on_missing,
            "dedup_policy": sel_stats.get("dedup_policy"),
            "sylph_options": args.sylph_options,
        },
        "selected": len(accessions),
        "deduplicated_local": sel_stats.get("deduplicated_local", 0),
        "reused_mirror": reused_mirror,
        "reused_cache": reused_cache,
        "fetched": len(fetched_files),
        "missing": len(missing_rows),
        "syldb_inspect": inspect_meta,
    }
    (outdir / "prefilter_metadata.json").write_text(
        json.dumps(metadata, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
