#!/usr/bin/env python3
"""Download and cache species-representative genome bundles from one or more EBI MGnify catalogues."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import os
import re
import shutil
import sys
import threading
import time
import urllib.error
import urllib.parse
import urllib.request
import zlib
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any


DEFAULT_BASE_URL = "https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes"
_ALLOWED_EBI_HOSTS = frozenset({"www.ebi.ac.uk", "ebi.ac.uk", "ftp.ebi.ac.uk"})
_CANONICAL_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*/v\d+(?:\.\d+)*$")
_SLUG_RE = re.compile(r"^([A-Za-z0-9][A-Za-z0-9._-]*)-(v\d+(?:-\d+)*)$")
_SAFE_SEGMENT_RE = re.compile(r"^[A-Za-z0-9][A-Za-z0-9._-]*$")
_FTP_PREFIX_RE = re.compile(r"/(?:all_genomes|species_catalogue)/([^/]+)/([^/]+)/")
_RETRYABLE_HTTP = {429, 500, 502, 503, 504}
_HTML_SNIFF_RE = re.compile(rb"^\s*(?:<!doctype\s+html|<html\b|<head\b|<body\b)", re.IGNORECASE)


def _validate_safe_segment(value: str, label: str) -> str:
    """Validate a single path segment (no slashes, NUL, whitespace, leading dots, or traversal)."""
    cleaned = (value or "").strip()
    if (
        not cleaned
        or cleaned in {".", ".."}
        or "/" in cleaned
        or "\\" in cleaned
        or "\x00" in cleaned
        or ".." in cleaned
        or not _SAFE_SEGMENT_RE.fullmatch(cleaned)
    ):
        raise ValueError(f"Unsafe MGnify {label}: {value!r}")
    return cleaned


def _ensure_within_root(path: Path, root: Path, label: str) -> Path:
    """Resolve both path and root (following symlinks) and require containment within root."""
    root_res = root.resolve()
    path_res = path.resolve()
    if path_res != root_res and root_res not in path_res.parents:
        raise ValueError(
            f"Refusing to access {label} outside root '{root_res}': resolved '{path_res}'"
        )
    return path_res


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def normalize_catalogue_spec(raw: str) -> str:
    """Normalize an EBI MGnify catalogue identifier, web URL, or FTP URL to '<biome>/<version>'.

    Examples:
        'human-skin-v1-0' -> 'human-skin/v1.0'
        'human-skin/v1.0' -> 'human-skin/v1.0'
        'human-oral-v1-0-1' -> 'human-oral/v1.0.1'
        'https://www.ebi.ac.uk/metagenomics/genome-catalogues/human-skin-v1-0' -> 'human-skin/v1.0'
        'https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/human-skin/v1.0/' -> 'human-skin/v1.0'
    """
    token = (raw or "").strip()
    if not token:
        raise ValueError("Empty MGnify catalogue identifier")
    if any(ch.isspace() for ch in token):
        raise ValueError(f"Whitespace is not allowed in MGnify catalogue identifier: {raw!r}")

    if token.startswith(("http://", "https://", "ftp://")):
        parsed = urllib.parse.urlparse(token)
        if parsed.query or parsed.fragment:
            raise ValueError(f"Unexpected query or fragment in MGnify catalogue URL: {raw!r}")
        host = (parsed.hostname or "").lower()
        if host not in _ALLOWED_EBI_HOSTS:
            raise ValueError(
                f"Unrecognized EBI MGnify host {host!r} in URL {raw!r}. "
                f"Expected one of {sorted(_ALLOWED_EBI_HOSTS)} or a catalogue ID like 'human-skin-v1-0'."
            )
        raw_segs = [seg for seg in parsed.path.split("/") if seg]
        if any(seg in {".", ".."} for seg in raw_segs):
            raise ValueError(f"Invalid path traversal in MGnify catalogue URL: {raw!r}")
        if "genome-catalogues" in raw_segs:
            idx = raw_segs.index("genome-catalogues")
            tail = raw_segs[idx + 1 :]
            if len(tail) != 1:
                raise ValueError(
                    f"Expected exactly one catalogue ID after 'genome-catalogues/' in URL: {raw!r}"
                )
            token = tail[0]
        elif "mgnify_genomes" in raw_segs:
            idx = raw_segs.index("mgnify_genomes")
            tail = raw_segs[idx + 1 :]
            if len(tail) != 2:
                raise ValueError(
                    f"Expected exactly '<biome>/<version>' after 'mgnify_genomes/' in URL: {raw!r}"
                )
            token = f"{tail[0]}/{tail[1]}"
        else:
            raise ValueError(f"Unrecognized EBI MGnify catalogue URL: {raw!r}")

    token = token.strip("/")
    if any(seg in {".", ".."} for seg in token.split("/")):
        raise ValueError(f"Invalid path traversal in MGnify catalogue identifier: {raw!r}")

    if "/" not in token:
        m = _SLUG_RE.match(token)
        if not m:
            raise ValueError(
                f"Invalid MGnify catalogue identifier {raw!r}. "
                "Use '<biome>/<version>' (e.g. 'human-skin/v1.0'), catalogue ID (e.g. 'human-skin-v1-0'), "
                "or an EBI MGnify catalogue URL."
            )
        biome, ver_slug = m.group(1), m.group(2)
        token = f"{biome}/{ver_slug.replace('-', '.')}"

    if not _CANONICAL_RE.match(token):
        raise ValueError(
            f"Invalid normalized MGnify catalogue {token!r} (from {raw!r}). "
            "Expected '<biome>/v<major>.<minor>[.<patch>]'."
        )
    return token


def parse_catalogue_list(raw_specs: list[str]) -> list[str]:
    """Parse one or more comma-separated catalogue arguments into unique normalized specs."""
    normalized: list[str] = []
    seen: set[str] = set()
    for item in raw_specs:
        for part in item.split(","):
            part = part.strip()
            if not part:
                continue
            cat = normalize_catalogue_spec(part)
            if cat in seen:
                raise ValueError(f"Duplicate MGnify catalogue requested: '{cat}'")
            seen.add(cat)
            normalized.append(cat)
    if not normalized:
        raise ValueError("No MGnify catalogues specified")
    return normalized


def _verified_marker_path(path: Path) -> Path:
    return path.parent / f".{path.name}.verified"


def _write_verified_marker(
    path: Path,
    *,
    root: Path,
    size: int,
    content_length: int | None,
    sha256: str,
    source_url: str,
) -> None:
    marker = _verified_marker_path(path)
    _ensure_within_root(marker, root, "verified marker")
    tmp = path.parent / f".{path.name}.verified.part.{os.getpid()}.{threading.get_ident()}"
    _ensure_within_root(tmp, root, "verified marker temp")
    tmp.write_text(
        json.dumps(
            {
                "size": size,
                "content_length": content_length,
                "sha256": sha256,
                "source_url": source_url,
            },
            sort_keys=True,
        )
        + "\n",
        encoding="utf-8",
    )
    os.replace(tmp, marker)


def _verify_gzip_complete(path: Path) -> bool:
    try:
        with open(path, "rb") as raw_fh:
            if raw_fh.read(2) != b"\x1f\x8b":
                return False
        with gzip.open(path, "rb") as gz_fh:
            while gz_fh.read(256 * 1024):
                pass
        return True
    except (gzip.BadGzipFile, EOFError, OSError, zlib.error):
        return False


def _looks_like_html(head_bytes: bytes) -> bool:
    return bool(_HTML_SNIFF_RE.match(head_bytes))


def _head_content_length(url: str, *, timeout: int = 30) -> int | None:
    try:
        req = urllib.request.Request(url, method="HEAD", headers={"User-Agent": "tethys-nf/1.2"})
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            cl = resp.headers.get("Content-Length")
            return int(cl) if cl and cl.strip().isdigit() else None
    except (urllib.error.URLError, TimeoutError, OSError, ValueError):
        return None


def _is_valid_cached_file(
    path: Path,
    *,
    root: Path,
    expect_gz: bool,
    url: str,
    timeout: int = 30,
) -> bool:
    """Validate a cached file against its source-bound SHA-256 marker.

    - Marked files must match recorded size, content_length, source_url, and actual SHA-256
      (detects local corruption and changed mirror origins without redundant HTTP GETs).
    - Unmarked legacy files are only certified when HEAD confirms exact Content-Length
      (and gzip files pass full decompression EOF, and plain files do not look like HTML);
      if HEAD fails or does not match, the file is re-fetched rather than trusted blindly.
    """
    _ensure_within_root(path, root, "cached file")
    if not path.is_file():
        return False
    size = path.stat().st_size
    if size == 0:
        return False

    marker = _verified_marker_path(path)
    _ensure_within_root(marker, root, "cached marker")
    if marker.is_file():
        try:
            meta = json.loads(marker.read_text(encoding="utf-8"))
            recorded_sha = meta.get("sha256")
            recorded_url = meta.get("source_url")
            cl = meta.get("content_length")
            if (
                meta.get("size") == size
                and (cl is None or cl == size)
                and recorded_url == url
                and isinstance(recorded_sha, str)
                and len(recorded_sha) == 64
                and _sha256_file(path) == recorded_sha
            ):
                return True
        except (OSError, ValueError, TypeError):
            pass
        # Marker invalid, corrupt bytes, or different mirror origin -> re-fetch cleanly
        path.unlink(missing_ok=True)
        marker.unlink(missing_ok=True)
        return False

    # Unmarked legacy cache file: require explicit HEAD Content-Length agreement before certifying
    if expect_gz and not _verify_gzip_complete(path):
        path.unlink(missing_ok=True)
        return False
    if not expect_gz:
        with open(path, "rb") as fh:
            if _looks_like_html(fh.read(512)):
                path.unlink(missing_ok=True)
                return False

    remote_len = _head_content_length(url, timeout=timeout)
    if remote_len is None:
        print(
            f"[tethys-fetch-mgnify] Cannot verify unmarked cached file {path.name} "
            "(HEAD Content-Length unavailable); re-fetching.",
            file=sys.stderr,
        )
        path.unlink(missing_ok=True)
        return False
    if remote_len != size:
        print(
            f"[tethys-fetch-mgnify] Removing truncated cached file {path.name} "
            f"(local={size} bytes, remote={remote_len} bytes)",
            file=sys.stderr,
        )
        path.unlink(missing_ok=True)
        return False

    digest = _sha256_file(path)
    _write_verified_marker(
        path,
        root=root,
        size=size,
        content_length=remote_len,
        sha256=digest,
        source_url=url,
    )
    return True


def _download_atomic(
    url: str,
    dst: Path,
    *,
    root: Path,
    retries: int = 5,
    timeout: int = 60,
    expect_gz: bool = False,
) -> bool:
    """Download URL to dst atomically with Content-Length, HTML-sniff, SHA-256, and gzip EOF verification.

    Returns False on HTTP 404.
    """
    _ensure_within_root(dst, root, "download destination")
    dst.parent.mkdir(parents=True, exist_ok=True)
    _ensure_within_root(dst.parent, root, "download parent")
    tmp = dst.parent / f".{dst.name}.part.{os.getpid()}.{threading.get_ident()}"
    _ensure_within_root(tmp, root, "download temp")

    for attempt in range(1, max(1, retries) + 1):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "tethys-nf/1.2"})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                ctype = (resp.headers.get("Content-Type") or "").lower()
                if "text/html" in ctype:
                    raise ValueError(f"Unexpected HTML response when fetching {url}")
                cl_hdr = resp.headers.get("Content-Length")
                expected_len = int(cl_hdr) if cl_hdr and cl_hdr.strip().isdigit() else None
                bytes_written = 0
                head_buf = bytearray()
                hasher = hashlib.sha256()
                with open(tmp, "wb") as out:
                    while True:
                        chunk = resp.read(1024 * 1024)
                        if not chunk:
                            break
                        if len(head_buf) < 512:
                            head_buf.extend(chunk[: 512 - len(head_buf)])
                        hasher.update(chunk)
                        out.write(chunk)
                        bytes_written += len(chunk)
            if bytes_written == 0:
                raise ValueError(f"Downloaded empty file from {url}")
            if expected_len is not None and bytes_written != expected_len:
                raise ValueError(
                    f"Truncated download from {url}: expected {expected_len} bytes, got {bytes_written}"
                )
            if expect_gz:
                if not _verify_gzip_complete(tmp):
                    raise ValueError(f"Downloaded file from {url} is truncated or not valid gzip")
            elif _looks_like_html(bytes(head_buf)):
                raise ValueError(f"Unexpected HTML payload when fetching {url}")
            os.replace(tmp, dst)
            _write_verified_marker(
                dst,
                root=root,
                size=bytes_written,
                content_length=expected_len,
                sha256=hasher.hexdigest(),
                source_url=url,
            )
            return True
        except urllib.error.HTTPError as exc:
            tmp.unlink(missing_ok=True)
            if exc.code == 404:
                return False
            if exc.code in _RETRYABLE_HTTP and attempt < retries:
                time.sleep(min(2.0 ** attempt, 15.0))
                continue
            raise RuntimeError(f"HTTP {exc.code} downloading {url}: {exc.reason}") from exc
        except (urllib.error.URLError, TimeoutError, OSError, ValueError, zlib.error) as exc:
            tmp.unlink(missing_ok=True)
            if attempt < retries:
                time.sleep(min(2.0 ** attempt, 15.0))
                continue
            raise RuntimeError(f"Failed to download {url} after {retries} attempts: {exc}") from exc
    return False


def _parse_species_reps(meta_path: Path) -> list[dict[str, str]]:
    """Return unique species representative records from genomes-all_metadata.tsv.

    Strictly validates every representative identifier and path prefix before returning,
    and resolves per species (preferring explicit Genome == Species_rep rows while still
    preserving species represented only via member rows).
    """
    reps: dict[str, dict[str, str]] = {}
    fallback_reps: dict[str, dict[str, str]] = {}

    with open(meta_path, "r", encoding="utf-8", errors="replace") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            raise ValueError(f"Empty or malformed MGnify metadata table: {meta_path}")
        gcol = next((c for c in ("Genome", "genome", "genome_id") if c in reader.fieldnames), None)
        scol = next((c for c in ("Species_rep", "species_rep", "mgnify_species_id") if c in reader.fieldnames), None)
        lcol = next((c for c in ("Lineage", "lineage") if c in reader.fieldnames), None)
        fcol = next((c for c in ("FTP_download", "ftp_download") if c in reader.fieldnames), None)
        if not gcol or not scol:
            raise ValueError(
                f"MGnify metadata {meta_path} missing required Genome/Species_rep columns "
                f"(found: {reader.fieldnames})"
            )

        for row in reader:
            gid = (row.get(gcol) or "").strip()
            sp_raw = (row.get(scol) or "").strip()
            if not sp_raw:
                continue
            sp = _validate_safe_segment(sp_raw, "species representative ID")
            lineage = (row.get(lcol) or "").strip() if lcol else ""
            ftp_val = (row.get(fcol) or "").strip() if fcol else ""
            prefix = sp[:-2] if len(sp) > 2 else sp
            if ftp_val:
                if "\\" in ftp_val or "\x00" in ftp_val:
                    raise ValueError(f"Unsafe MGnify metadata FTP_download path: {ftp_val!r}")
                ftp_parts = urllib.parse.urlsplit(ftp_val).path.split("/")
                if ".." in ftp_parts or "." in ftp_parts:
                    raise ValueError(f"Path traversal in MGnify metadata FTP_download: {ftp_val!r}")
                m = _FTP_PREFIX_RE.search(ftp_val)
                if m and m.group(2) == sp:
                    prefix = _validate_safe_segment(m.group(1), "catalogue directory prefix")
            prefix = _validate_safe_segment(prefix, "catalogue directory prefix")

            rec = {"genome_id": sp, "species_rep": sp, "lineage": lineage, "prefix": prefix}
            if gid == sp:
                reps[sp] = rec
            elif sp not in fallback_reps:
                fallback_reps[sp] = rec

    merged: dict[str, dict[str, str]] = dict(fallback_reps)
    merged.update(reps)
    if not merged:
        raise ValueError(f"No species representatives found in {meta_path}")
    return [merged[k] for k in sorted(merged.keys())]


def _fetch_file_with_gz_fallback(
    genome_url_base: str,
    genome_cache_dir: Path,
    base_filename: str,
    *,
    cache_root: Path,
    prefer_gz: bool,
    retries: int,
    timeout: int,
) -> tuple[Path, bool]:
    """Fetch a genome file, trying preferred compression first then the alternate extension."""
    _validate_safe_segment(base_filename, "genome filename")
    candidates = [
        (f"{base_filename}.gz", True),
        (base_filename, False),
    ]
    if not prefer_gz:
        candidates.reverse()

    for fname, is_gz in candidates:
        cached = genome_cache_dir / fname
        url = f"{genome_url_base}/{fname}"
        if _is_valid_cached_file(cached, root=cache_root, expect_gz=is_gz, url=url, timeout=timeout):
            return cached, is_gz

    for fname, is_gz in candidates:
        cached = genome_cache_dir / fname
        url = f"{genome_url_base}/{fname}"
        if _download_atomic(url, cached, root=cache_root, retries=retries, timeout=timeout, expect_gz=is_gz):
            return cached, is_gz

    raise FileNotFoundError(
        f"Neither '{base_filename}' nor '{base_filename}.gz' found at {genome_url_base}"
    )


def _stage_file(src: Path, dst: Path, *, cache_root: Path, stage_root: Path) -> None:
    _ensure_within_root(src, cache_root, "staged source")
    _ensure_within_root(dst, stage_root, "staged destination")
    dst.parent.mkdir(parents=True, exist_ok=True)
    _ensure_within_root(dst.parent, stage_root, "staged parent")
    if dst.exists() or dst.is_symlink():
        dst.unlink()
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def fetch_catalogues(
    catalogues: list[str],
    cache_dir: Path,
    outdir: Path,
    *,
    base_url: str = DEFAULT_BASE_URL,
    include_faa: bool = False,
    threads: int = 4,
    retries: int = 4,
    timeout: int = 60,
) -> dict[str, Any]:
    base_url = base_url.rstrip("/")
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_root = cache_dir.resolve()
    stage_root = outdir / "catalogues"
    stage_root.mkdir(parents=True, exist_ok=True)
    stage_root_res = stage_root.resolve()

    genome_owners: dict[str, str] = {}
    meta_rows: list[dict[str, str]] = []
    catalogue_summaries: list[dict[str, Any]] = []

    for cat in catalogues:
        cat_url = f"{base_url}/{cat}"
        cat_cache = cache_root / cat
        _ensure_within_root(cat_cache, cache_root, "catalogue cache dir")
        cat_cache.mkdir(parents=True, exist_ok=True)

        meta_cache = cat_cache / "genomes-all_metadata.tsv"
        meta_url = f"{cat_url}/genomes-all_metadata.tsv"
        if not _is_valid_cached_file(meta_cache, root=cache_root, expect_gz=False, url=meta_url, timeout=timeout):
            ok = _download_atomic(meta_url, meta_cache, root=cache_root, retries=retries, timeout=timeout, expect_gz=False)
            if not ok:
                raise FileNotFoundError(
                    f"MGnify catalogue metadata not found at {meta_url}. "
                    f"Verify catalogue name '{cat}' at https://www.ebi.ac.uk/metagenomics/browse/genomes/"
                )

        reps = _parse_species_reps(meta_cache)
        cat_stage_dir = stage_root_res / cat.replace("/", "__")
        _ensure_within_root(cat_stage_dir, stage_root_res, "catalogue staging dir")

        # Validate all IDs, prefixes, and resolved destinations BEFORE any per-genome network or filesystem I/O
        for rec in reps:
            gid = _validate_safe_segment(rec["genome_id"], "genome ID")
            prefix = _validate_safe_segment(rec["prefix"], "catalogue prefix")
            if gid in genome_owners:
                raise ValueError(
                    f"Duplicate MGnify species representative '{gid}' across catalogues "
                    f"'{genome_owners[gid]}' and '{cat}'"
                )
            genome_owners[gid] = cat
            _ensure_within_root(cat_cache / "species_catalogue" / prefix / gid / "genome", cache_root, "genome cache dir")
            _ensure_within_root(cat_stage_dir / gid, stage_root_res, "genome staging dir")

        # Probe first genome once to detect whether this catalogue stores .gz or uncompressed files
        first = reps[0]
        first_url_base = f"{cat_url}/species_catalogue/{first['prefix']}/{first['genome_id']}/genome"
        first_cache = cat_cache / "species_catalogue" / first["prefix"] / first["genome_id"] / "genome"
        _, prefer_gz = _fetch_file_with_gz_fallback(
            first_url_base,
            first_cache,
            f"{first['genome_id']}.fna",
            cache_root=cache_root,
            prefer_gz=True,
            retries=retries,
            timeout=timeout,
        )

        def _fetch_one(rec: dict[str, str]) -> dict[str, str]:
            gid = rec["genome_id"]
            prefix = rec["prefix"]
            g_url_base = f"{cat_url}/species_catalogue/{prefix}/{gid}/genome"
            g_cache = cat_cache / "species_catalogue" / prefix / gid / "genome"
            needed = [f"{gid}.fna", f"{gid}.gff", f"{gid}_eggNOG.tsv"]
            if include_faa:
                needed.append(f"{gid}.faa")
            for base_fn in needed:
                cached_path, _ = _fetch_file_with_gz_fallback(
                    g_url_base,
                    g_cache,
                    base_fn,
                    cache_root=cache_root,
                    prefer_gz=prefer_gz,
                    retries=retries,
                    timeout=timeout,
                )
                dst = cat_stage_dir / gid / cached_path.name
                _stage_file(cached_path, dst, cache_root=cache_root, stage_root=stage_root_res)
            return {
                "Genome": gid,
                "Species_rep": rec["species_rep"],
                "Lineage": rec["lineage"],
                "catalog_version": cat,
            }

        workers = max(1, min(int(threads), len(reps)))
        fetched_rows: list[dict[str, str]] = []
        with ThreadPoolExecutor(max_workers=workers) as pool:
            futs = [pool.submit(_fetch_one, rec) for rec in reps]
            for fut in as_completed(futs):
                fetched_rows.append(fut.result())

        fetched_rows.sort(key=lambda r: r["Genome"])
        meta_rows.extend(fetched_rows)
        catalogue_summaries.append(
            {
                "catalogue": cat,
                "url": cat_url,
                "n_species_reps": len(fetched_rows),
                "compressed": prefer_gz,
            }
        )
        print(
            f"[tethys-fetch-mgnify] {cat}: {len(fetched_rows)} species representative(s) ready",
            file=sys.stderr,
        )

    meta_out = outdir / "mgnify_metadata.tsv"
    with open(meta_out, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(
            fh, fieldnames=["Genome", "Species_rep", "Lineage", "catalog_version"], delimiter="\t"
        )
        writer.writeheader()
        for row in sorted(meta_rows, key=lambda r: r["Genome"]):
            writer.writerow(row)

    summary = {
        "base_url": base_url,
        "cache_dir": str(cache_root),
        "include_faa": bool(include_faa),
        "n_genomes": len(meta_rows),
        "catalogues": catalogue_summaries,
    }
    (outdir / "fetch_manifest.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return summary


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Fetch and cache species-representative genome bundles from one or more EBI MGnify catalogues."
    )
    parser.add_argument(
        "--catalogues",
        required=True,
        action="append",
        help="Comma-separated EBI MGnify catalogue names or URLs (e.g. human-skin-v1-0,human-skin-eukaryotes-v1-0).",
    )
    parser.add_argument(
        "--cache_dir",
        required=True,
        help="Writable cache directory for downloaded EBI MGnify files.",
    )
    parser.add_argument(
        "--base_url",
        default=os.environ.get("TETHYS_MGNIFY_BASE_URL", DEFAULT_BASE_URL),
        help=f"Base URL for EBI MGnify FTP mirror (default: {DEFAULT_BASE_URL}).",
    )
    parser.add_argument(
        "--include_faa",
        action="store_true",
        help="Also fetch *.faa[.gz] protein FASTA files (required when CheckM2 is enabled).",
    )
    parser.add_argument("--threads", type=int, default=4, help="Concurrent downloads (default: 4).")
    parser.add_argument("--retries", type=int, default=4, help="Download retries per file (default: 4).")
    parser.add_argument("--timeout", type=int, default=60, help="HTTP timeout in seconds (default: 60).")
    parser.add_argument("-o", "--outdir", required=True, help="Output staging directory.")
    args = parser.parse_args(argv)

    catalogues = parse_catalogue_list(args.catalogues)
    fetch_catalogues(
        catalogues=catalogues,
        cache_dir=Path(args.cache_dir),
        outdir=Path(args.outdir),
        base_url=args.base_url,
        include_faa=args.include_faa,
        threads=args.threads,
        retries=args.retries,
        timeout=args.timeout,
    )


if __name__ == "__main__":
    main()
