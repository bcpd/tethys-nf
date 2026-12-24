#!/usr/bin/env python3
"""Cluster genomes from a Skani edge list into deterministic species clusters."""

from __future__ import annotations

import argparse
import math
import pickle
import sys
from collections import deque
from pathlib import Path


AF_MODES = ("relaxed", "strict", "ref", "query")


def load_identifiers(path: str) -> dict[str, str]:
    """Load unique tab-delimited (member_id, filepath) rows from --identifiers."""
    id2path: dict[str, str] = {}
    with open(path, encoding="utf-8") as fh:
        for line_no, raw in enumerate(fh, start=1):
            line = raw.rstrip("\r\n")
            if not line.strip():
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                raise ValueError(
                    f"Malformed identifier row at line {line_no} in {path}: expected 2 tab-separated fields"
                )
            member_id = parts[0].strip()
            filepath = parts[1].strip()
            if not member_id:
                raise ValueError(f"Empty identifier at line {line_no} in {path}")
            if member_id in id2path:
                raise ValueError(f"Duplicate identifier in --identifiers: '{member_id}'")
            id2path[member_id] = filepath

    if not id2path:
        raise ValueError(f"No genome identifiers found in {path}")
    return id2path


def _parse_finite_float(raw: str, label: str, line_no: int) -> float:
    try:
        value = float(raw)
    except ValueError as exc:
        raise ValueError(f"Invalid numeric {label} at edge line {line_no}: {raw!r}") from exc
    if not math.isfinite(value):
        raise ValueError(f"Non-finite {label} at edge line {line_no}: {raw!r}")
    return value


def _passes_af(af_ref: float, af_query: float, threshold: float, af_mode: str) -> bool:
    if af_mode == "relaxed":
        return max(af_ref, af_query) >= threshold
    if af_mode == "strict":
        return min(af_ref, af_query) >= threshold
    if af_mode == "ref":
        return af_ref >= threshold
    if af_mode == "query":
        return af_query >= threshold
    raise ValueError(f"Unsupported --af_mode: {af_mode!r}")


def normalize_endpoint(raw: str, use_basename: bool) -> str:
    token = raw.strip()
    return Path(token).name if use_basename else token


def build_adjacency(
    stream,
    id2path: dict[str, str],
    *,
    use_basename: bool,
    ani_threshold: float,
    af_threshold: float,
    af_mode: str,
) -> tuple[dict[str, set[str]], list[tuple[str, str]]]:
    """Parse edge list rows, validate endpoints, and return adjacency list + accepted edges."""
    adjacency: dict[str, set[str]] = {member: set() for member in id2path}
    accepted_edges: list[tuple[str, str]] = []

    for line_no, raw in enumerate(stream, start=1):
        line = raw.rstrip("\r\n")
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) < 4:
            raise ValueError(
                f"Malformed edge row at line {line_no}: expected at least 4 tab-separated columns, got {len(fields)}"
            )
        if af_mode in {"relaxed", "strict", "query"} and len(fields) < 5:
            raise ValueError(
                f"Malformed edge row at line {line_no}: --af_mode '{af_mode}' requires 5 columns "
                f"(ref, query, ani, af_ref, af_query), got {len(fields)}"
            )

        q = normalize_endpoint(fields[0], use_basename)
        s = normalize_endpoint(fields[1], use_basename)
        if q not in id2path:
            raise ValueError(
                f"Edge endpoint '{q}' (raw: '{fields[0]}') at line {line_no} is not present in --identifiers"
            )
        if s not in id2path:
            raise ValueError(
                f"Edge endpoint '{s}' (raw: '{fields[1]}') at line {line_no} is not present in --identifiers"
            )

        ani = _parse_finite_float(fields[2], "ANI", line_no)
        af_ref = _parse_finite_float(fields[3], "Align_fraction_ref", line_no)
        af_query = (
            _parse_finite_float(fields[4], "Align_fraction_query", line_no)
            if len(fields) >= 5
            else af_ref
        )

        if ani >= ani_threshold and _passes_af(af_ref, af_query, af_threshold, af_mode):
            if q != s:
                adjacency[q].add(s)
                adjacency[s].add(q)
                accepted_edges.append((q, s))

    return adjacency, accepted_edges


def connected_components(adjacency: dict[str, set[str]]) -> list[list[str]]:
    """Return deterministically ordered connected components with sorted members."""
    visited: set[str] = set()
    components: list[list[str]] = []

    for start in sorted(adjacency.keys()):
        if start in visited:
            continue
        comp: list[str] = []
        queue: deque[str] = deque([start])
        visited.add(start)
        while queue:
            node = queue.popleft()
            comp.append(node)
            for neighbor in sorted(adjacency[node]):
                if neighbor not in visited:
                    visited.add(neighbor)
                    queue.append(neighbor)
        comp.sort()
        components.append(comp)

    components.sort(key=lambda comp: (comp[0], len(comp)))
    return components


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(
        description="Group genome assemblies into species-level clusters from Skani pairwise edges."
    )
    parser.add_argument(
        "--basename",
        action="store_true",
        help="Normalize edge endpoints to their filename basenames before matching --identifiers",
    )
    parser.add_argument("-t", "--ani", type=float, default=95.0, help="Minimum ANI threshold (default: 95.0)")
    parser.add_argument("-a", "--af", type=float, default=50.0, help="Minimum alignment fraction threshold (default: 50.0)")
    parser.add_argument(
        "--af_mode",
        choices=AF_MODES,
        default="relaxed",
        help="Alignment fraction comparison mode across ref/query (default: relaxed)",
    )
    parser.add_argument("--cluster_prefix", default="PSLC-", help="Prefix for cluster IDs (default: PSLC-)")
    parser.add_argument("-o", "--out", required=True, help="Output genome_clusters.tsv path")
    parser.add_argument("--identifiers", required=True, help="TSV mapping member_id to assembly path")
    parser.add_argument("--export_graph", help="Optional path to pickle NetworkX cluster graph")
    parser.add_argument("--export_dict", help="Optional path to pickle member_id -> cluster_id dict")
    parser.add_argument("--export_representatives", required=True, help="Output representatives.tsv path")
    args = parser.parse_args(argv)

    id2path = load_identifiers(args.identifiers)
    adjacency, accepted_edges = build_adjacency(
        sys.stdin,
        id2path,
        use_basename=args.basename,
        ani_threshold=args.ani,
        af_threshold=args.af,
        af_mode=args.af_mode,
    )

    components = connected_components(adjacency)

    # Assert exact 1-to-1 partition of all declared assemblies
    clustered_members = [member for comp in components for member in comp]
    if len(clustered_members) != len(id2path) or set(clustered_members) != set(id2path.keys()):
        raise RuntimeError(
            "Internal clustering partition error: clustered members do not match --identifiers"
        )

    clusters: list[tuple[str, str, str]] = []
    rep_rows: list[tuple[str, str, str]] = []
    member_to_cluster: dict[str, str] = {}

    for idx, comp in enumerate(components, start=1):
        cid = f"{args.cluster_prefix}{idx:05d}"
        for member in comp:
            clusters.append((cid, member, id2path[member]))
            member_to_cluster[member] = cid
        rep = comp[0]
        rep_rows.append((cid, rep, id2path[rep]))

    with open(args.out, "w", encoding="utf-8") as out:
        out.write("cluster_id\tmember_id\tpath\n")
        for row in clusters:
            out.write("\t".join(row) + "\n")

    with open(args.export_representatives, "w", encoding="utf-8") as rep:
        rep.write("cluster_id\trepresentative_id\tpath\n")
        for row in rep_rows:
            rep.write("\t".join(row) + "\n")

    if args.export_dict:
        with open(args.export_dict, "wb") as fh:
            pickle.dump(member_to_cluster, fh)

    if args.export_graph:
        try:
            import networkx as nx
        except ImportError:
            sys.stderr.write(
                "[edgelist_to_clusters] WARNING: networkx not installed; skipping --export_graph\n"
            )
        else:
            graph = nx.Graph()
            for member in sorted(id2path.keys()):
                graph.add_node(member)
            for q, s in accepted_edges:
                graph.add_edge(q, s)
            with open(args.export_graph, "wb") as fh:
                pickle.dump(graph, fh)


if __name__ == "__main__":
    main()
