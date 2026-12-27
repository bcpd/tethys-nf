#!/usr/bin/env python3
"""Ingest EBI MGnify pre-annotated genome bundles into Tethys assemblies, CDS .ffn, and canonical KO tables."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import shutil
import sys
import urllib.parse
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from tethys.annotations import is_gzip_file, iter_fasta_records, open_text_maybe_gz, parse_eggnog_annotations


# Full IUPAC nucleotide complement table
_IUPAC_COMPLEMENT = str.maketrans(
    "ACGTRYSWKMBDHVNacgtryswkmbdhvn",
    "TGCAYRSWMKVHDBNtgcayrswmkvhdbn",
)

# Exact bundle filename matchers. Companion artifacts (such as *_rRNAs.fasta*,
# *_tRNAs.fasta*, *_pan-genome*, *_antismash*, *_braker*, *_metaeuk*, etc.) are
# filtered ONLY after complete genome bundles are identified, so genuine genome
# bundles whose IDs end in e.g. "_genes", "_cds", or "_metaeuk" are never dropped.
_ASM_RE = re.compile(r"^(.+?)\.(fna|fa|fasta)(\.gz)?$", re.IGNORECASE)
_COMPANION_SUFFIX_RE = re.compile(
    r"^(?:rRNAs?|tRNAs?|pan-genome|pangenome|prokka|cds|genes"
    r"|antismash|crisprcasfinder|dbcan|defense_finder|gecco"
    r"|mobilome|sanntis|braker|metaeuk|interproscan)(?:[._-].*)?$",
    re.IGNORECASE,
)
_FFN_RE = re.compile(r"^(.+?)\.ffn(\.gz)?$", re.IGNORECASE)
_GFF_RE = re.compile(r"^(.+?)\.gff3?(\.gz)?$", re.IGNORECASE)
_FAA_RE = re.compile(r"^(.+?)\.faa(\.gz)?$", re.IGNORECASE)
_EGGNOG_RE = re.compile(r"^(.+?)(?:_eggNOG\.tsv|\.emapper\.annotations)(\.gz)?$", re.IGNORECASE)


@dataclass
class MgnifyBundle:
    genome_id: str
    assembly: Path
    eggnog_tsv: Path
    gff: Path | None = None
    ffn: Path | None = None
    faa: Path | None = None
    mgnify_species_id: str = ""
    eggnog_db_version: str = ""
    catalog_version: str = ""


def _validate_genome_id(genome_id: str) -> str:
    gid = genome_id.strip()
    if not gid or gid in {".", ".."} or any(ch in gid for ch in ("/", "\\", "\x00")):
        raise ValueError(f"Unsafe or empty MGnify genome_id: {genome_id!r}")
    return gid


def _revcomp(seq: str) -> str:
    return seq.translate(_IUPAC_COMPLEMENT)[::-1]


def _copy_decompressed(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if is_gzip_file(src):
        with gzip.open(src, "rb") as fin, dst.open("wb") as fout:
            shutil.copyfileobj(fin, fout)
    else:
        shutil.copyfile(src, dst)


def _load_assembly_contigs(asm_path: Path) -> dict[str, str]:
    contigs: dict[str, str] = {}
    for cid, seq in iter_fasta_records(asm_path):
        if cid in contigs:
            raise ValueError(f"Duplicate contig ID '{cid}' in assembly {asm_path}")
        contigs[cid] = seq
    if not contigs:
        raise ValueError(f"Empty assembly FASTA: {asm_path}")
    return contigs


def _parse_gff3_attrs(attr_str: str) -> dict[str, str]:
    attrs: dict[str, str] = {}
    for item in attr_str.split(";"):
        item = item.strip()
        if not item or "=" not in item:
            continue
        k, v = item.split("=", 1)
        attrs[urllib.parse.unquote(k.strip())] = urllib.parse.unquote(v.strip())
    return attrs


def _is_tolerable_gff_orphan_subset(ko_queries: set[str], target_set: set[str]) -> bool:
    """Allow a strictly <1% (min 100 KO genes) set of eggNOG KO queries absent from GFF3 CDS features.

    Real EBI MGnify prokaryotic GFF3s occasionally omit 1-3 Prodigal CDSs (e.g. overlapping
    rRNAs/ncRNAs filtered during GFF post-processing) that remain in *_eggNOG.tsv.
    Truncated files, wrong ID namespaces, and small fixtures still fail fast.
    """
    if not ko_queries:
        return True
    missing = len(ko_queries - target_set)
    if missing == 0:
        return True
    if len(ko_queries) < 100:
        return False
    return (100 * missing) < len(ko_queries)


def _extract_cds_from_gff3(
    gff_path: Path,
    contigs: dict[str, str],
    ko_queries: set[str],
    genome_id: str,
) -> list[tuple[str, str]]:
    """Extract CDS nucleotide sequences from GFF3 + assembly contigs with IUPAC revcomp and split-CDS assembly.

    Supports both prokaryotic GFF3s (CDS grouped by shared ID or locus_tag) and eukaryotic
    multi-exon GFF3s (such as EBI MGnify BRAKER/AUGUSTUS/MetaEuk annotations, where CDS exons
    have distinct per-exon IDs and share a transcript Parent= matching eggNOG/FAA IDs).
    Validates internal GFF3 phase continuity across spliced exons and trims any nonzero
    initial 5' phase offset so extracted CDS sequences start in-frame.
    """
    raw_rows: list[tuple[int, str, int, int, str, str, dict[str, str]]] = []
    transcript_ids: set[str] = set()
    with open_text_maybe_gz(gff_path) as fh:
        for line_no, raw in enumerate(fh, start=1):
            line = raw.rstrip("\r\n")
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 9:
                raise ValueError(f"Malformed GFF3 row at line {line_no} in {gff_path}: expected 9 columns")
            ftype = cols[2]
            if ftype.lower() in {"mrna", "transcript"}:
                t_attrs = _parse_gff3_attrs(cols[8])
                if t_attrs.get("ID"):
                    transcript_ids.add(t_attrs["ID"])
                continue
            if ftype != "CDS":
                continue
            seqid = cols[0]
            if seqid not in contigs:
                raise ValueError(f"GFF3 contig '{seqid}' at line {line_no} not found in assembly for '{genome_id}'")
            start, end = int(cols[3]), int(cols[4])
            strand, phase = cols[6], cols[7]
            if strand not in {"+", "-"}:
                raise ValueError(f"Invalid GFF3 strand {strand!r} at line {line_no} in {gff_path}")
            if phase not in {"0", "1", "2"}:
                raise ValueError(f"Invalid GFF3 CDS phase {phase!r} at line {line_no} in {gff_path}; expected 0, 1, or 2")
            contig_len = len(contigs[seqid])
            if start < 1 or end < start or end > contig_len:
                raise ValueError(
                    f"Out-of-bounds GFF3 coordinates {start}..{end} (contig '{seqid}' len={contig_len}) "
                    f"at line {line_no} in {gff_path}"
                )
            attrs = _parse_gff3_attrs(cols[8])
            for attr_key in ("ID", "locus_tag", "Parent"):
                val = attrs.get(attr_key)
                if val is not None and any(ch.isspace() for ch in val):
                    raise ValueError(
                        f"Whitespace in decoded GFF3 {attr_key}={val!r} at line {line_no} in {gff_path}"
                    )
            raw_rows.append((line_no, seqid, start, end, strand, phase, attrs))

    if not raw_rows:
        if ko_queries:
            raise ValueError(
                f"Genome '{genome_id}' has {len(ko_queries)} KO-annotated queries in eggNOG TSV "
                f"but 0 CDS features in {gff_path}"
            )
        return []

    # Select grouping namespace without collapsing distinct prokaryotic CDSs sharing a non-transcript Parent.
    all_have_parent = all(bool(r[6].get("Parent")) for r in raw_rows)
    parent_set: set[str] = set()
    raw_id_set: set[str] = set()
    raw_lt_set: set[str] = set()
    has_multi_parent_row = False
    for _, _, _, _, _, _, attrs in raw_rows:
        if attrs.get("ID"):
            raw_id_set.add(attrs["ID"])
        if attrs.get("locus_tag"):
            raw_lt_set.add(attrs["locus_tag"])
        if attrs.get("Parent"):
            parents = [tok.strip() for tok in attrs["Parent"].split(",") if tok.strip()]
            if len(parents) > 1:
                has_multi_parent_row = True
            for p_id in parents:
                parent_set.add(p_id)

    if ko_queries:
        id_exact = bool(raw_id_set) and ko_queries.issubset(raw_id_set)
        lt_exact = bool(raw_lt_set) and ko_queries.issubset(raw_lt_set)
        parent_exact = all_have_parent and bool(parent_set) and ko_queries.issubset(parent_set)
        if id_exact or lt_exact:
            group_by_parent = False
        elif parent_exact:
            group_by_parent = True
        else:
            id_tol = bool(raw_id_set) and _is_tolerable_gff_orphan_subset(ko_queries, raw_id_set)
            lt_tol = bool(raw_lt_set) and _is_tolerable_gff_orphan_subset(ko_queries, raw_lt_set)
            parent_tol = all_have_parent and bool(parent_set) and _is_tolerable_gff_orphan_subset(ko_queries, parent_set)
            if parent_tol and not (id_tol or lt_tol):
                group_by_parent = True
            elif parent_tol:
                p_miss = len(ko_queries - parent_set)
                best_non_p = min(
                    len(ko_queries - raw_id_set) if id_tol else len(ko_queries),
                    len(ko_queries - raw_lt_set) if lt_tol else len(ko_queries),
                )
                group_by_parent = (p_miss < best_non_p) or (
                    p_miss == best_non_p and parent_set.issubset(transcript_ids)
                )
            else:
                group_by_parent = False
    else:
        group_by_parent = all_have_parent and bool(parent_set) and parent_set.issubset(transcript_ids)
        if not group_by_parent and has_multi_parent_row:
            raise ValueError(
                f"Ambiguous multi-parent CDS features without mRNA/transcript records or KO annotations "
                f"in {gff_path}; supply --ffn directly"
            )

    # Group CDS parts by explicit namespace so ID=x and locus_tag=x on distinct features never merge
    grouped: dict[tuple[str, str], list[tuple[str, int, int, str, str, dict[str, str]]]] = defaultdict(list)
    order: list[tuple[str, str]] = []
    for line_no, seqid, start, end, strand, phase, attrs in raw_rows:
        if group_by_parent:
            parents = [tok.strip() for tok in attrs["Parent"].split(",") if tok.strip()]
            for p_id in parents:
                group_key = ("Parent", p_id)
                if group_key not in grouped:
                    order.append(group_key)
                grouped[group_key].append((seqid, start, end, strand, phase, attrs))
        else:
            if attrs.get("ID"):
                group_key = ("ID", attrs["ID"])
            elif attrs.get("locus_tag"):
                group_key = ("locus_tag", attrs["locus_tag"])
            else:
                group_key = ("line", f"{genome_id}_cds_{line_no}")
            if group_key not in grouped:
                order.append(group_key)
            grouped[group_key].append((seqid, start, end, strand, phase, attrs))

    # Assemble sequences per CDS group and collect candidate ID / locus_tag / Parent names
    assembled: list[tuple[str | None, str | None, str | None, str]] = []
    for key in order:
        parts = grouped[key]
        seqids = {p[0] for p in parts}
        strands = {p[3] for p in parts}
        if len(seqids) > 1 or len(strands) > 1:
            raise ValueError(
                f"Unsupported trans-spliced or mixed-strand split CDS '{key}' in {gff_path}; supply --ffn directly"
            )
        seqid = parts[0][0]
        strand = parts[0][3]
        contig_seq = contigs[seqid]
        # Reject overlapping or circular-origin-spanning split CDS segments; require --ffn for circular joins
        asc_parts = sorted(parts, key=lambda p: (p[1], p[2]))
        if len(asc_parts) > 1:
            for prev_p, next_p in zip(asc_parts, asc_parts[1:]):
                if prev_p[2] >= next_p[1]:
                    raise ValueError(
                        f"Overlapping split CDS intervals for '{key}' in {gff_path}; supply --ffn directly"
                    )
            expected_order = list(reversed(asc_parts)) if strand == "-" else asc_parts
            if asc_parts[0][1] == 1 and asc_parts[-1][2] == len(contig_seq) and parts != expected_order:
                raise ValueError(
                    f"Circular-origin-wrapping split CDS '{key}' on contig '{seqid}' in {gff_path}; supply --ffn directly"
                )
        # Transcript order: ascending for '+', descending for '-'
        parts_sorted = list(reversed(asc_parts)) if strand == "-" else asc_parts
        # Validate internal GFF3 phase continuity across consecutive exons
        for prev_p, next_p in zip(parts_sorted, parts_sorted[1:]):
            prev_len = prev_p[2] - prev_p[1] + 1
            prev_phase = int(prev_p[4])
            next_phase = int(next_p[4])
            expected_next_phase = (3 - ((prev_len - prev_phase) % 3)) % 3
            if next_phase != expected_next_phase:
                raise ValueError(
                    f"Inconsistent GFF3 internal CDS phase for '{key[1]}' in {gff_path}: "
                    f"exon {prev_p[1]}..{prev_p[2]} (len={prev_len}, phase={prev_phase}) "
                    f"expects next phase {expected_next_phase}, got {next_phase} "
                    f"at {next_p[1]}..{next_p[2]}; supply --ffn directly"
                )
        pieces = []
        for _, s, e, _, _, _ in parts_sorted:
            sub = contig_seq[s - 1 : e]
            pieces.append(_revcomp(sub) if strand == "-" else sub)
        seq = "".join(pieces)
        # Apply the 5'-most exon's GFF3 phase offset (0, 1, or 2) so partial-5' CDSs start in-frame
        initial_phase = int(parts_sorted[0][4])
        if initial_phase:
            seq = seq[initial_phase:]
        if not seq:
            raise ValueError(
                f"GFF3 CDS '{key[1]}' in {gff_path} is empty after applying initial phase offset {initial_phase}"
            )
        if group_by_parent:
            assembled.append((None, None, key[1], seq))
        else:
            part_ids = {p[5].get("ID") for p in parts if p[5].get("ID")}
            part_lts = {p[5].get("locus_tag") for p in parts if p[5].get("locus_tag")}
            part_parents = {p[5].get("Parent") for p in parts if p[5].get("Parent")}
            if len(part_ids) > 1 or len(part_lts) > 1 or len(part_parents) > 1:
                raise ValueError(
                    f"Conflicting ID/locus_tag/Parent attributes across split CDS parts for '{key[1]}' in {gff_path}; "
                    "supply --ffn directly"
                )
            assembled.append((next(iter(part_ids), None), next(iter(part_lts), None), None, seq))

    if group_by_parent:
        parent_names = [a[2] for a in assembled]
        parent_name_set = {x for x in parent_names if x}
        if ko_queries and not ko_queries.issubset(parent_name_set):
            missing_p_all = sorted(ko_queries - parent_name_set)
            if _is_tolerable_gff_orphan_subset(ko_queries, parent_name_set):
                print(
                    f"WARNING: MGnify genome '{genome_id}' has {len(missing_p_all)}/{len(ko_queries)} "
                    f"eggNOG KO query(ies) absent from GFF3 CDS Parent transcripts "
                    f"(e.g. {missing_p_all[:5]}); omitting unextractable orphan KO rows.",
                    file=sys.stderr,
                )
            else:
                raise ValueError(
                    f"Could not map all eggNOG KO queries to GFF3 Parent transcripts for '{genome_id}' "
                    f"(unmatched by Parent: {missing_p_all[:5]})"
                )
        records: list[tuple[str, str]] = []
        seen_p: set[str] = set()
        for _, _, pid, seq in assembled:
            if not pid:
                raise ValueError(f"CDS feature missing Parent identifier in {gff_path}")
            if pid in seen_p:
                raise ValueError(f"Duplicate CDS Parent ID '{pid}' extracted from {gff_path}")
            seen_p.add(pid)
            records.append((pid, seq))
        return records

    # O(N) detection of cross-feature ID/locus_tag alias collisions (feature A ID == feature B locus_tag)
    id_to_idx: dict[str, int] = {}
    for idx, (cid, _, _, _) in enumerate(assembled):
        if cid:
            if cid in id_to_idx:
                raise ValueError(f"Duplicate GFF3 CDS ID '{cid}' in {gff_path}")
            id_to_idx[cid] = idx
    for idx, (cid, lt, _, _) in enumerate(assembled):
        if lt and lt in id_to_idx and id_to_idx[lt] != idx:
            raise ValueError(
                f"Ambiguous GFF3 ID/locus_tag collision on '{lt}' across distinct CDS features in {gff_path}"
            )

    # Select unambiguous CDS identifier key matching 100% of KO-bearing queries
    id_names = [a[0] for a in assembled]
    lt_names = [a[1] for a in assembled]
    id_set = {x for x in id_names if x}
    lt_set = {x for x in lt_names if x}
    id_unique = all(id_names) and len(id_set) == len(assembled)
    lt_unique = all(lt_names) and len(lt_set) == len(assembled)

    use_locus_tag = False
    if ko_queries:
        id_exact = id_unique and ko_queries.issubset(id_set)
        lt_exact = lt_unique and ko_queries.issubset(lt_set)
        id_tol = id_unique and _is_tolerable_gff_orphan_subset(ko_queries, id_set)
        lt_tol = lt_unique and _is_tolerable_gff_orphan_subset(ko_queries, lt_set)
        if id_exact:
            use_locus_tag = False
        elif lt_exact:
            use_locus_tag = True
        elif id_tol or lt_tol:
            if id_tol and lt_tol:
                use_locus_tag = len(ko_queries - lt_set) < len(ko_queries - id_set)
            else:
                use_locus_tag = bool(lt_tol)
            chosen_set = lt_set if use_locus_tag else id_set
            chosen_label = "locus_tag" if use_locus_tag else "ID"
            orphan_kos = sorted(ko_queries - chosen_set)
            print(
                f"WARNING: MGnify genome '{genome_id}' has {len(orphan_kos)}/{len(ko_queries)} "
                f"eggNOG KO query(ies) absent from GFF3 CDS {chosen_label} features "
                f"(e.g. {orphan_kos[:5]}); omitting unextractable orphan KO rows.",
                file=sys.stderr,
            )
        else:
            missing_id = sorted(ko_queries - id_set)[:5]
            missing_lt = sorted(ko_queries - lt_set)[:5]
            raise ValueError(
                f"Could not map all eggNOG KO queries uniquely to GFF3 CDS features for '{genome_id}' "
                f"(unmatched by ID: {missing_id}; unmatched by locus_tag: {missing_lt})"
            )
    else:
        if id_unique:
            use_locus_tag = False
        elif lt_unique:
            use_locus_tag = True
        else:
            raise ValueError(f"GFF3 CDS features lack unique ID or locus_tag identifiers in {gff_path}")

    records = []
    seen: set[str] = set()
    for cid, lt, _, seq in assembled:
        name = (lt if use_locus_tag else cid) or cid or lt
        if not name:
            raise ValueError(f"CDS feature missing ID/locus_tag in {gff_path}")
        if name in seen:
            raise ValueError(f"Duplicate CDS ID '{name}' extracted from {gff_path}")
        seen.add(name)
        records.append((name, seq))
    return records


def _is_companion_of_complete(stem: str, complete_ids: set[str]) -> bool:
    for base in complete_ids:
        prefix = f"{base}_"
        if stem.startswith(prefix) and _COMPANION_SUFFIX_RE.match(stem[len(prefix) :]):
            return True
    return False


def _discover_mgnify_dir(mgnify_dir: Path) -> list[MgnifyBundle]:
    raw_by_id: dict[str, dict[str, list[Path]]] = defaultdict(lambda: defaultdict(list))
    for path in sorted(mgnify_dir.rglob("*")):
        if not path.is_file():
            continue
        name = path.name
        matched_kind: tuple[str, str] | None = None
        if m := _EGGNOG_RE.match(name):
            matched_kind = (m.group(1), "eggnog_tsv")
        elif m := _FFN_RE.match(name):
            matched_kind = (m.group(1), "ffn")
        elif m := _GFF_RE.match(name):
            matched_kind = (m.group(1), "gff")
        elif m := _FAA_RE.match(name):
            matched_kind = (m.group(1), "faa")
        elif m := _ASM_RE.match(name):
            matched_kind = (m.group(1), "assembly")

        if matched_kind is None:
            continue
        stem, kind = matched_kind
        raw_by_id[stem][kind].append(path)

    if not raw_by_id:
        raise ValueError(f"No MGnify genome bundles found under {mgnify_dir}")

    # Identify complete bundles first so legitimate genome IDs ending in e.g. "_genes",
    # "_cds", or "_metaeuk" are never discarded by companion filtering.
    complete_ids = {
        gid
        for gid, files in raw_by_id.items()
        if "assembly" in files and "eggnog_tsv" in files and ("ffn" in files or "gff" in files)
    }

    by_id: dict[str, dict[str, Path]] = {}
    for gid in sorted(raw_by_id.keys()):
        if gid not in complete_ids and _is_companion_of_complete(gid, complete_ids):
            continue
        safe_gid = _validate_genome_id(gid)
        by_id[safe_gid] = {}
        for kind, paths in raw_by_id[gid].items():
            if len(paths) > 1:
                raise ValueError(
                    f"Ambiguous duplicate '{kind}' files for MGnify genome '{safe_gid}': "
                    f"{paths[0]} and {paths[1]}"
                )
            by_id[safe_gid][kind] = paths[0]

    if not by_id:
        raise ValueError(f"No MGnify genome bundles found under {mgnify_dir}")

    bundles: list[MgnifyBundle] = []
    for gid in sorted(by_id.keys()):
        files = by_id[gid]
        if "assembly" not in files:
            raise ValueError(f"MGnify genome '{gid}' is missing an assembly FASTA (.fna/.fa/.fasta[.gz])")
        if "eggnog_tsv" not in files:
            raise ValueError(f"MGnify genome '{gid}' is missing an eggNOG annotation TSV (*_eggNOG.tsv[.gz])")
        if "ffn" not in files and "gff" not in files:
            raise ValueError(f"MGnify genome '{gid}' requires either .ffn[.gz] or .gff[.gz]")
        bundles.append(
            MgnifyBundle(
                genome_id=gid,
                assembly=files["assembly"],
                eggnog_tsv=files["eggnog_tsv"],
                gff=files.get("gff"),
                ffn=files.get("ffn"),
                faa=files.get("faa"),
            )
        )
    return bundles


def _load_mgnify_manifest(manifest_path: Path) -> list[MgnifyBundle]:
    parent = manifest_path.parent
    text = manifest_path.read_text(encoding="utf-8")
    first_line = next((l for l in text.splitlines() if l.strip()), "")
    delim = "\t" if "\t" in first_line else ","
    reader = csv.DictReader(text.splitlines(), delimiter=delim)
    required = {"genome_id", "assembly", "eggnog_tsv"}
    if not reader.fieldnames or not required.issubset(set(reader.fieldnames)):
        raise ValueError(f"MGnify manifest {manifest_path} must include columns: {sorted(required)}")

    def _resolve(val: str | None) -> Path | None:
        raw = (val or "").strip()
        if not raw:
            return None
        p = Path(raw)
        resolved = p if p.is_absolute() else (parent / p).resolve()
        if resolved.is_file():
            return resolved
        raise FileNotFoundError(f"MGnify manifest path not found: {raw!r} (resolved relative to {parent})")

    bundles: list[MgnifyBundle] = []
    seen_ids: set[str] = set()
    for row in reader:
        gid = _validate_genome_id(row["genome_id"])
        if gid in seen_ids:
            raise ValueError(f"Duplicate genome_id '{gid}' in MGnify manifest {manifest_path}")
        seen_ids.add(gid)
        asm = _resolve(row.get("assembly"))
        egg = _resolve(row.get("eggnog_tsv"))
        gff = _resolve(row.get("gff"))
        ffn = _resolve(row.get("ffn"))
        faa = _resolve(row.get("faa"))
        if not asm or not egg:
            raise ValueError(f"Missing assembly or eggnog_tsv for '{gid}' in {manifest_path}")
        if not ffn and not gff:
            raise ValueError(f"MGnify manifest row '{gid}' must specify either ffn or gff")
        bundles.append(
            MgnifyBundle(
                genome_id=gid,
                assembly=asm,
                eggnog_tsv=egg,
                gff=gff,
                ffn=ffn,
                faa=faa,
                mgnify_species_id=(row.get("mgnify_species_id") or "").strip(),
                eggnog_db_version=(row.get("eggnog_db_version") or "").strip(),
                catalog_version=(row.get("catalog_version") or "").strip(),
            )
        )
    if not bundles:
        raise ValueError(f"MGnify manifest {manifest_path} contained 0 genome rows")
    return sorted(bundles, key=lambda b: b.genome_id)


def _load_mgnify_metadata(meta_path: Path) -> tuple[dict[str, str], dict[str, str]]:
    species_by_genome: dict[str, str] = {}
    catalog_by_genome: dict[str, str] = {}
    with open_text_maybe_gz(meta_path) as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            return species_by_genome, catalog_by_genome
        gcol = next((c for c in ("Genome", "genome", "genome_id") if c in reader.fieldnames), None)
        scol = next((c for c in ("Species_rep", "species_rep", "mgnify_species_id") if c in reader.fieldnames), None)
        ccol = next((c for c in ("catalog_version", "Catalog_version") if c in reader.fieldnames), None)
        if gcol and (scol or ccol):
            for row in reader:
                gid = (row.get(gcol) or "").strip()
                if not gid:
                    continue
                if scol and row.get(scol):
                    species_by_genome[gid] = row[scol].strip()
                if ccol and row.get(ccol):
                    catalog_by_genome[gid] = row[ccol].strip()
    return species_by_genome, catalog_by_genome


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Ingest EBI MGnify pre-annotated genomes into Tethys assemblies, CDS .ffn, and KO annotations."
    )
    src = parser.add_mutually_exclusive_group(required=True)
    src.add_argument("--mgnify_dir", type=str, help="Directory of MGnify genome bundles")
    src.add_argument("--mgnify_manifest", type=str, help="CSV/TSV manifest of MGnify genome files")
    parser.add_argument("--mgnify_metadata", type=str, default=None, help="Optional MGnify genomes-all_metadata.tsv")
    parser.add_argument("--require_faa", action="store_true", help="Fail if any MGnify genome lacks a non-empty .faa")
    parser.add_argument("-o", "--outdir", required=True, help="Output directory")
    args = parser.parse_args(argv)

    bundles = (
        _discover_mgnify_dir(Path(args.mgnify_dir))
        if args.mgnify_dir
        else _load_mgnify_manifest(Path(args.mgnify_manifest))
    )
    meta_species, meta_catalogs = (
        _load_mgnify_metadata(Path(args.mgnify_metadata)) if args.mgnify_metadata else ({}, {})
    )

    outdir = Path(args.outdir)
    asm_dir = outdir / "assemblies"
    cds_dir = outdir / "cds"
    faa_dir = outdir / "faa"
    asm_dir.mkdir(parents=True, exist_ok=True)
    cds_dir.mkdir(parents=True, exist_ok=True)
    faa_dir.mkdir(parents=True, exist_ok=True)

    global_gene_owner: dict[str, str] = {}
    all_ko_pairs: set[tuple[str, str]] = set()
    inventory_rows: list[dict[str, Any]] = []
    tool_versions: set[str] = set()
    db_versions: set[str] = set()
    catalog_versions: set[str] = set()
    species_ids: dict[str, str] = {}
    n_zero_ko = 0

    for bundle in bundles:
        gid = bundle.genome_id
        dst_asm = asm_dir / f"{gid}.fna"
        dst_cds = cds_dir / f"{gid}.ffn"
        _copy_decompressed(bundle.assembly, dst_asm)
        contigs = _load_assembly_contigs(dst_asm)

        ko_map, egg_stats = parse_eggnog_annotations(bundle.eggnog_tsv)
        if egg_stats.get("detected_tool_version"):
            tool_versions.add(str(egg_stats["detected_tool_version"]))
        if bundle.eggnog_db_version:
            db_versions.add(bundle.eggnog_db_version)
        cat_ver = bundle.catalog_version or meta_catalogs.get(gid, "")
        if cat_ver:
            catalog_versions.add(cat_ver)
        sp_id = bundle.mgnify_species_id or meta_species.get(gid, "")
        if sp_id:
            species_ids[gid] = sp_id

        if bundle.ffn is not None:
            _copy_decompressed(bundle.ffn, dst_cds)
            extraction_mode = "ffn"
            cds_ids: list[str] = []
            seen_local: set[str] = set()
            for gene_id, _ in iter_fasta_records(dst_cds):
                if gene_id in seen_local:
                    raise ValueError(f"Duplicate CDS gene ID '{gene_id}' in {bundle.ffn}")
                seen_local.add(gene_id)
                cds_ids.append(gene_id)
            missing_kos = sorted(set(ko_map.keys()) - seen_local)
            if missing_kos:
                raise ValueError(
                    f"MGnify genome '{gid}' has {len(missing_kos)} KO-annotated queries absent from "
                    f"{bundle.ffn} (e.g. {', '.join(missing_kos[:10])})"
                )
        else:
            assert bundle.gff is not None
            extraction_mode = "gff3+fna"
            cds_records = _extract_cds_from_gff3(bundle.gff, contigs, set(ko_map.keys()), gid)
            with dst_cds.open("w", encoding="utf-8") as fh:
                for gene_id, seq in cds_records:
                    fh.write(f">{gene_id}\n{seq}\n")
            cds_ids = [gene_id for gene_id, _ in cds_records]

        for gene_id in cds_ids:
            if gene_id in global_gene_owner:
                raise ValueError(
                    f"Duplicate gene ID '{gene_id}' across MGnify genomes '{global_gene_owner[gene_id]}' and '{gid}'"
                )
            global_gene_owner[gene_id] = gid

        cds_id_set = set(cds_ids)
        unmapped_ko_genes = sorted(set(ko_map.keys()) - cds_id_set)
        if unmapped_ko_genes:
            for orphan in unmapped_ko_genes:
                ko_map.pop(orphan, None)

        if not ko_map:
            n_zero_ko += 1
        for gene_id, kos in ko_map.items():
            for ko in kos:
                all_ko_pairs.add((gene_id, ko))

        dst_faa_rel = None
        if bundle.faa is not None:
            dst_faa = faa_dir / f"{gid}.faa"
            _copy_decompressed(bundle.faa, dst_faa)
            if dst_faa.stat().st_size == 0:
                raise ValueError(f"Empty MGnify protein FASTA for '{gid}': {bundle.faa}")
            faa_ids: set[str] = set()
            for prot_id, _ in iter_fasta_records(dst_faa):
                if prot_id in faa_ids:
                    raise ValueError(f"Duplicate protein ID '{prot_id}' in MGnify .faa for '{gid}': {bundle.faa}")
                faa_ids.add(prot_id)
            if not faa_ids:
                raise ValueError(f"MGnify protein FASTA contains 0 records for '{gid}': {bundle.faa}")
            cds_id_set = set(cds_ids)
            only_cds = sorted(cds_id_set - faa_ids)
            only_faa = sorted(faa_ids - cds_id_set)
            if only_cds:
                raise ValueError(
                    f"MGnify .faa protein IDs do not match CDS gene inventory for '{gid}' "
                    f"(missing from .faa: {only_cds[:5]}; only in .faa: {only_faa[:5]})"
                )
            if only_faa:
                print(
                    f"WARNING: MGnify .faa for '{gid}' has {len(only_faa)} extra protein(s) absent from "
                    f"extracted CDS (e.g. {only_faa[:5]}); retaining full .faa for QC.",
                    file=sys.stderr,
                )
            dst_faa_rel = f"faa/{gid}.faa"
        elif args.require_faa:
            raise FileNotFoundError(
                f"MGnify genome '{gid}' is missing a .faa protein file required for CheckM2 "
                f"(supply .faa or pass --skip_checkm2 true)"
            )

        inventory_rows.append(
            {
                "genome_id": gid,
                "original_assembly_name": bundle.assembly.name,
                "assembly": f"assemblies/{gid}.fna",
                "cds": f"cds/{gid}.ffn",
                "faa": dst_faa_rel,
                "mgnify_species_id": sp_id or None,
                "eggnog_db_version": bundle.eggnog_db_version or None,
                "catalog_version": cat_ver or None,
                "extraction_mode": extraction_mode,
                "n_cds": len(cds_ids),
                "n_ko_genes": len(ko_map),
                "n_unmapped_ko_genes": len(unmapped_ko_genes),
            }
        )

    with gzip.open(outdir / "gene_inventory.tsv.gz", "wt", encoding="utf-8") as fh:
        fh.write("id_genome\tid_gene\n")
        for gene_id in sorted(global_gene_owner.keys()):
            fh.write(f"{global_gene_owner[gene_id]}\t{gene_id}\n")

    with gzip.open(outdir / "mgnify_annotations.tsv.gz", "wt", encoding="utf-8") as fh:
        fh.write("id_gene\tid_feature\n")
        for gene_id, ko in sorted(all_ko_pairs):
            fh.write(f"{gene_id}\t{ko}\n")

    (outdir / "mgnify_inventory.json").write_text(
        json.dumps({"genomes": inventory_rows}, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    provenance = {
        "type": "mgnify_preannotated",
        "backend": "eggnog",
        "tool_version": ",".join(sorted(tool_versions)) if tool_versions else "unknown",
        "db_version": ",".join(sorted(db_versions)) if db_versions else "unknown",
        "db_checksum": "unavailable",
        "db_checksum_mode": "unavailable",
        "catalog_version": ",".join(sorted(catalog_versions)) if catalog_versions else "unknown",
        "n_genomes": len(bundles),
        "n_zero_ko_genomes": n_zero_ko,
        "genome_ids": [row["genome_id"] for row in inventory_rows],
        "species_ids": species_ids,
        "per_genome": {
            row["genome_id"]: {
                "mgnify_species_id": row["mgnify_species_id"],
                "eggnog_db_version": row["eggnog_db_version"],
                "catalog_version": row["catalog_version"],
            }
            for row in inventory_rows
        },
    }
    (outdir / "mgnify_provenance.json").write_text(
        json.dumps(provenance, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
