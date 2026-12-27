#!/usr/bin/env python
# Portions adapted from Leviathan, commit ecb9f2c (July 21, 2025).
# Copyright 2025 Josh L. Espinoza.
# Licensed under the Apache License, Version 2.0.
#
# Modified by the tethys-nf contributors for Nextflow integration,
# EMBL-EBI pathway scoring, input/integrity validation, and profiling correctness.
# See LICENSE and NOTICE.
from collections import defaultdict
import ast
import gzip
import os


def normalize_profile_sample_id(sample_dir):
    return sample_dir[len("sample="):] if sample_dir.startswith("sample=") else sample_dir


def discover_profile_samples(profiling_directory):
    samples = {}
    for directory, _, _ in os.walk(profiling_directory, followlinks=True):
        if directory == profiling_directory or os.path.basename(directory) != "output":
            continue
        raw_sample = os.path.basename(os.path.dirname(directory))
        sample_id = normalize_profile_sample_id(raw_sample)
        if sample_id in samples:
            raise ValueError(
                f"Duplicate normalized sample ID '{sample_id}' in {profiling_directory}: "
                f"{samples[sample_id]} and {directory}"
            )
        samples[sample_id] = directory
    return dict(sorted(samples.items()))


def find_profile_tables(profiling_directory, filename):
    tables = []
    missing = []
    for directory, _, filenames in os.walk(profiling_directory, followlinks=True):
        if directory == profiling_directory or os.path.basename(directory) != "output":
            continue
        if filename in filenames:
            tables.append(os.path.join(directory, filename))
        else:
            missing.append(os.path.basename(os.path.dirname(directory)))

    # A completely absent table group may be optional. A partial group loses sample data.
    if tables and missing:
        raise ValueError(f"Missing {filename} for sample(s): {', '.join(sorted(missing))}")
    return sorted(
        tables,
        key=lambda p: (normalize_profile_sample_id(os.path.basename(os.path.dirname(os.path.dirname(p)))), p),
    )


def _parse_feature_set(value):
    value = value.strip()
    if not value or value == "set()":
        return set()
    if value.startswith("{") or value.startswith("[") or value.startswith("("):
        try:
            parsed = ast.literal_eval(value)
        except (ValueError, SyntaxError) as exc:
            raise ValueError(f"Malformed feature collection in annotations: {value!r}") from exc
        if isinstance(parsed, str):
            tok = parsed.strip()
            return {tok} if tok else set()
        if isinstance(parsed, (set, frozenset, list, tuple)):
            out = set()
            for item in parsed:
                if not isinstance(item, str) or not item.strip():
                    raise ValueError(
                        f"Feature collection in annotations must contain non-empty strings, got {value!r}"
                    )
                out.add(item.strip())
            return out
        raise ValueError(f"Unsupported feature collection type in annotations: {value!r}")
    return {value}


def read_annotations(filepath, format="pykofamsearch"):
    gene_to_features = defaultdict(set)
    reformatted = {
        "custom",
        "pykofamsearch-reformatted",
        "pyhmmsearch-reformatted",
    }

    opener = gzip.open if str(filepath).endswith(".gz") else open
    with opener(filepath, "rt") as handle:
        first = True
        for raw_line in handle:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if first and fields[0] in {"id_gene", "gene", "query", "target"}:
                first = False
                continue
            first = False

            if format in {"pykofamsearch", "pyhmmsearch"}:
                if len(fields) >= 2:
                    feat = fields[1].strip()
                    if feat:
                        gene_to_features[fields[0]].add(feat)
            elif format in reformatted:
                if len(fields) >= 2:
                    parsed = _parse_feature_set(fields[1])
                    if parsed:
                        gene_to_features[fields[0]].update(parsed)
            else:
                raise ValueError(f"Unsupported annotation format: {format}")

    return {gene: set(features) for gene, features in gene_to_features.items() if features}
