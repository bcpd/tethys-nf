#!/usr/bin/env python
"""Zero-pickle EMBL-EBI kegg-pathways-completeness adapter for Tethys.

Parses plain-text KEGG module definitions (``modules_table.tsv``) using
``kegg-pathways-completeness``'s own ``GraphsGenerator.recursive_parsing`` and
``load_modules_kos`` helpers, then evaluates per-genome / per-cluster module
completeness via topological DAG dynamic programming (O(V + E) for constant-
total-weight DAGs such as all packaged EBI 1.4.4 definitions, with a state-
tracking fallback for custom graphs having unequal path weights).

Scoring semantics match EMBL-EBI ``kegg-pathways-completeness==1.4.4``:
- Sequential steps (space) and multi-subunit complexes (``+``) split weight
  proportionally across their components (partial subunit credit for ``+``).
- Alternative enzymes/routes (``,``) share parallel edges with equal weight.
- Optional subunits (``-Kxxxxx``) and missing-step placeholders (``--``) carry
  weight ``0`` and do not penalize completeness.
- Output coverage is normalized from EBI's ``0..100`` (2-decimal) percentage to
  ``[0.0, 1.0]``.
"""

from __future__ import annotations

import math
import tempfile
from collections import defaultdict
from dataclasses import dataclass
from importlib.resources import files as resource_files
from pathlib import Path
from typing import Iterable

import networkx as nx

EBI_ENGINE_NAME = "kegg-pathways-completeness"
MODULES_TABLE_FILENAME = "modules_table.tsv"
PACKAGED_PATHWAY_TOKEN = "packaged"


@dataclass(frozen=True)
class CompiledModuleGraph:
    """Compact topologically sorted representation of a single EBI module DAG."""

    n_nodes: int
    start_idx: int
    target_idx: int
    # For each node i in topological order: tuple of (pred_idx, edge_label, weight)
    node_preds: tuple[tuple[tuple[int, str, float], ...], ...]
    # Constant total 0->1 path weight when all paths share the same denominator,
    # or None when alternative paths have distinct total weights.
    const_total_weight: float | None


@dataclass(frozen=True)
class CompiledPathwayDatabase:
    """In-memory compiled EBI pathway database built purely from plain-text TSV."""

    modules_table_path: Path
    engine_version: str
    module_ids: tuple[str, ...]
    module_to_kos: dict[str, set[str]]
    ko_to_modules: dict[str, tuple[str, ...]]
    compiled: dict[str, CompiledModuleGraph]


def get_ebi_engine_version() -> str:
    """Return the installed ``kegg-pathways-completeness`` package version."""
    from kegg_pathways_completeness.bin.utils import get_version

    return str(get_version())


def get_packaged_modules_table_path() -> Path:
    """Return the path to ``modules_table.tsv`` packaged with ``kegg-pathways-completeness``."""
    resource = resource_files("kegg_pathways_completeness.pathways_data").joinpath(
        MODULES_TABLE_FILENAME
    )
    path = Path(str(resource))
    if not path.is_file():
        raise FileNotFoundError(
            f"Packaged EBI {MODULES_TABLE_FILENAME} not found at {path}"
        )
    return path


def resolve_modules_table_path(pathway_db: str | Path) -> tuple[Path, str]:
    """Resolve ``--pathway_database`` to ``(modules_table_tsv_path, source_kind)``.

    Supported inputs:
    - ``"packaged"`` (case-insensitive): uses ``kegg-pathways-completeness``'s
      bundled ``modules_table.tsv`` (source ``"packaged"``).
    - Local directory containing ``modules_table.tsv`` (source ``"local"``).
    - Local file path to a plain-text ``modules_table.tsv`` (source ``"local"``).
    """
    raw = str(pathway_db).strip()
    if not raw:
        raise ValueError("Empty pathway database path")
    if raw.lower() == PACKAGED_PATHWAY_TOKEN:
        return get_packaged_modules_table_path(), PACKAGED_PATHWAY_TOKEN

    candidate = Path(raw)
    if candidate.is_dir():
        tsv = candidate / MODULES_TABLE_FILENAME
        if not tsv.is_file():
            raise FileNotFoundError(
                f"Directory {candidate} does not contain {MODULES_TABLE_FILENAME}"
            )
        return tsv, "local"
    if candidate.is_file():
        return candidate, "local"
    raise FileNotFoundError(f"Pathway database not found: {raw}")


def validate_modules_table(tsv_path: str | Path) -> list[tuple[str, str, str, str]]:
    """Validate that ``tsv_path`` is a plain-text EBI ``modules_table.tsv``."""
    path = Path(tsv_path)
    if not path.is_file():
        raise FileNotFoundError(f"Missing pathway modules table: {path}")

    with open(path, "rb") as fh:
        head = fh.read(4)
    if not head:
        raise ValueError(f"Pathway modules table is empty: {path}")
    if head.startswith(b"\x1f\x8b") or head.startswith(b"\x80"):
        raise ValueError(
            f"Unsupported binary/gzip/pickle pathway file ({path}). "
            f"Tethys uses EMBL-EBI '{EBI_ENGINE_NAME}' plain-text '{MODULES_TABLE_FILENAME}' "
            f"(supply a local {MODULES_TABLE_FILENAME} or '--pathway_db packaged')."
        )

    try:
        text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError as exc:
        raise ValueError(
            f"Pathway modules table must be UTF-8 plain text ({path}): {exc}"
        ) from exc

    lines = [ln for ln in text.splitlines() if ln.strip()]
    if len(lines) < 2:
        raise ValueError(
            f"Pathway modules table must contain a header and at least one module row: {path}"
        )

    header = [col.strip() for col in lines[0].split("\t")]
    if len(header) != len(set(header)):
        seen_cols: set[str] = set()
        dup_cols = sorted({col for col in header if col in seen_cols or seen_cols.add(col)})
        raise ValueError(
            f"Pathway modules table ({path}) contains duplicate header columns: {dup_cols}"
        )
    if "module" not in header or "definition" not in header:
        raise ValueError(
            f"Pathway modules table ({path}) must have 'module' and 'definition' columns; "
            f"found {header!r}"
        )
    mod_idx = header.index("module")
    def_idx = header.index("definition")
    name_idx = header.index("name") if "name" in header else None
    cls_idx = header.index("class") if "class" in header else None

    rows: list[tuple[str, str, str, str]] = []
    seen_modules: set[str] = set()
    for line_no, line in enumerate(lines[1:], start=2):
        fields = line.split("\t")
        if len(fields) <= max(mod_idx, def_idx):
            raise ValueError(
                f"Malformed row at line {line_no} in {path}: expected at least "
                f"{max(mod_idx, def_idx) + 1} columns, got {len(fields)}"
            )
        raw_module = fields[mod_idx]
        module = raw_module.strip()
        definition = fields[def_idx].strip()
        if not module or not definition:
            raise ValueError(
                f"Empty module or definition at line {line_no} in {path}"
            )
        if raw_module != module:
            raise ValueError(
                f"Module ID has leading/trailing whitespace at line {line_no} in {path}: {raw_module!r}"
            )
        norm_module = module.upper()
        if norm_module in seen_modules:
            raise ValueError(
                f"Duplicate module ID '{module}' at line {line_no} in {path}"
            )
        seen_modules.add(norm_module)
        name = (
            fields[name_idx].strip()
            if name_idx is not None and len(fields) > name_idx
            else ""
        )
        cls = (
            fields[cls_idx].strip()
            if cls_idx is not None and len(fields) > cls_idx
            else ""
        )
        rows.append((module, definition, name, cls))

    if not rows:
        raise ValueError(f"No module definitions found in {path}")
    return rows


def load_ko_to_modules(
    tsv_path: str | Path,
) -> tuple[dict[str, set[str]], dict[str, set[str]]]:
    """Load ``(module_to_kos, ko_to_modules)`` directly from plain-text ``modules_table.tsv``."""
    from kegg_pathways_completeness.bin.utils import load_modules_kos

    validate_modules_table(tsv_path)
    module_to_kos: dict[str, set[str]] = load_modules_kos(str(tsv_path))
    ko_to_modules: dict[str, set[str]] = defaultdict(set)
    for mod, kos in module_to_kos.items():
        for ko in kos:
            ko_to_modules[ko].add(mod)
    return module_to_kos, dict(ko_to_modules)


def _compile_single_graph(graph: nx.MultiDiGraph) -> CompiledModuleGraph:
    topo = list(nx.topological_sort(graph))
    idx_map = {node: i for i, node in enumerate(topo)}
    node_preds: list[tuple[tuple[int, str, float], ...]] = []
    for node in topo:
        preds_for_node: list[tuple[int, str, float]] = []
        for pred, edge_map in graph.pred[node].items():
            pred_i = idx_map[pred]
            for _k, attrs in edge_map.items():
                preds_for_node.append(
                    (pred_i, str(attrs["label"]), float(attrs["weight"]))
                )
        node_preds.append(tuple(preds_for_node))

    n_nodes = len(topo)
    target_idx = idx_map[1]

    min_w = [math.inf] * n_nodes
    max_w = [-math.inf] * n_nodes
    start_idx = idx_map[0]
    min_w[start_idx] = 0.0
    max_w[start_idx] = 0.0
    for i in range(n_nodes):
        if i == start_idx:
            continue
        mn = math.inf
        mx = -math.inf
        for pi, _lbl, w in node_preds[i]:
            if min_w[pi] == math.inf:
                continue
            cand_mn = min_w[pi] + w
            cand_mx = max_w[pi] + w
            if cand_mn < mn:
                mn = cand_mn
            if cand_mx > mx:
                mx = cand_mx
        min_w[i] = mn
        max_w[i] = mx

    const_w: float | None = None
    if math.isfinite(min_w[target_idx]) and (max_w[target_idx] - min_w[target_idx] <= 1e-6):
        const_w = min_w[target_idx]

    return CompiledModuleGraph(
        n_nodes=n_nodes,
        start_idx=start_idx,
        target_idx=target_idx,
        node_preds=tuple(node_preds),
        const_total_weight=const_w,
    )


def build_compiled_module_graphs(tsv_path: str | Path) -> CompiledPathwayDatabase:
    """Build and compile all EBI module DAGs in-memory directly from plain-text TSV.

    Uses ``GraphsGenerator.recursive_parsing`` directly (bypassing ``make_graphs``'s
    per-module ``time.sleep(1)`` and avoiding ``graphs.pkl`` deserialization).
    """
    from kegg_pathways_completeness.bin.make_graphs import GraphsGenerator

    path = Path(tsv_path)
    rows = validate_modules_table(path)
    module_to_kos, ko_to_mod_sets = load_ko_to_modules(path)

    gen = GraphsGenerator(input_file=str(path), output_dir=tempfile.gettempdir())
    compiled: dict[str, CompiledModuleGraph] = {}
    ko_to_mods_acc: dict[str, set[str]] = defaultdict(set)

    for module_id, definition, _name, _cls in rows:
        graph = nx.MultiDiGraph()
        graph.add_node(0, color="green")
        graph.add_node(1, color="red")
        graph, dict_edges, _unnecessary = gen.recursive_parsing(
            G=graph,
            dict_edges={},
            unnecessary_nodes=[],
            expression=definition,
            start_node=0,
            end_node=1,
            weight=1,
        )
        compiled[module_id] = _compile_single_graph(graph)
        for token in dict_edges:
            if token:
                ko_to_mods_acc[token].add(module_id)

    for ko, mods in ko_to_mod_sets.items():
        ko_to_mods_acc[ko].update(mods)

    ko_to_modules = {ko: tuple(sorted(mods)) for ko, mods in ko_to_mods_acc.items()}
    return CompiledPathwayDatabase(
        modules_table_path=path,
        engine_version=get_ebi_engine_version(),
        module_ids=tuple(compiled.keys()),
        module_to_kos=module_to_kos,
        ko_to_modules=ko_to_modules,
        compiled=compiled,
    )


def score_module_completeness(
    spec: CompiledModuleGraph, present_kos: set[str] | frozenset[str]
) -> float:
    """Compute normalized module completeness in ``[0.0, 1.0]``.

    Runs in O(V + E) time for constant-total-weight DAGs (all packaged EBI 1.4.4
    module definitions). Custom graphs with unequal path weights use a state-tracking
    fallback whose runtime scales with the number of distinct reachable accumulated
    path weights (denominators rounded to 12 decimal places).
    """
    if not present_kos:
        return 0.0

    n_nodes = spec.n_nodes
    node_preds = spec.node_preds
    start_idx = spec.start_idx
    target_idx = spec.target_idx
    const_w = spec.const_total_weight

    if const_w is not None:
        if const_w <= 0.0:
            return 0.0
        dp = [math.inf] * n_nodes
        dp[start_idx] = 0.0
        for i in range(n_nodes):
            if i == start_idx:
                continue
            best = math.inf
            for pi, lbl, w in node_preds[i]:
                bp = dp[pi]
                if bp == math.inf:
                    continue
                cand = bp if lbl in present_kos else bp + w
                if cand < best:
                    best = cand
            dp[i] = best
        if not math.isfinite(dp[target_idx]):
            return 0.0
        metric = dp[target_idx] / const_w
    else:
        dp_map: list[dict[float, float]] = [{} for _ in range(n_nodes)]
        dp_map[start_idx] = {0.0: 0.0}
        for i in range(n_nodes):
            if i == start_idx:
                continue
            cur: dict[float, float] = {}
            for pi, lbl, w in node_preds[i]:
                present = lbl in present_kos
                for pw, pnew in dp_map[pi].items():
                    tw = round(pw + w, 12)
                    nnew = pnew if present else pnew + w
                    prev = cur.get(tw)
                    if prev is None or nnew < prev:
                        cur[tw] = nnew
            dp_map[i] = cur
        target_states = {tw: nw for tw, nw in dp_map[target_idx].items() if tw > 0.0}
        if not target_states:
            return 0.0
        metric = min(nw / tw for tw, nw in target_states.items())

    pct = round((1.0 - metric) * 100.0, 2)
    if pct <= 0.0:
        return 0.0
    if pct >= 100.0:
        return 1.0
    return pct / 100.0


def calculate_ebi_pathway_coverage(
    genome_to_features: dict[str, Iterable[str]],
    db: CompiledPathwayDatabase,
) -> dict[tuple[str, str], float]:
    """Compute ``{(genome_id, module_id): coverage_in_0_1}`` for all genomes/clusters."""
    coverages: dict[tuple[str, str], float] = {}
    ko_to_modules = db.ko_to_modules
    compiled = db.compiled

    for gid, feats in genome_to_features.items():
        feat_set = feats if isinstance(feats, (set, frozenset)) else set(feats)
        if not feat_set:
            continue
        candidate_modules: set[str] = set()
        for ko in feat_set:
            mods = ko_to_modules.get(ko)
            if mods:
                candidate_modules.update(mods)
        for mod in candidate_modules:
            cov = score_module_completeness(compiled[mod], feat_set)
            if cov > 0.0:
                coverages[(gid, mod)] = cov
    return coverages
