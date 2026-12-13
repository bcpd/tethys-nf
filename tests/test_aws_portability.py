from __future__ import annotations

import ast
import csv
import gzip
import hashlib
import http.server
import io
import json
import math
import os
import pickle
import re
import shlex
import shutil
import stat
import subprocess
import sys
import tarfile
import tempfile
import threading
import unittest
import zipfile
from collections import Counter
from dataclasses import dataclass, field
from importlib.util import find_spec
from pathlib import Path
from typing import Any


REPO = Path(__file__).resolve().parents[1]
TABULAR_DEPS = ("numpy", "pandas", "pyarrow")
NETCDF_DEPS = ("numpy", "pandas", "xarray", "h5netcdf")

AWS_CREDENTIAL_ENV_VARS = (
    "AWS_ACCESS_KEY_ID",
    "AWS_SECRET_ACCESS_KEY",
    "AWS_SESSION_TOKEN",
    "AWS_PROFILE",
    "AWS_DEFAULT_PROFILE",
    "AWS_SHARED_CREDENTIALS_FILE",
    "AWS_CONFIG_FILE",
    "AWS_WEB_IDENTITY_TOKEN_FILE",
    "AWS_ROLE_ARN",
    "AWS_CONTAINER_CREDENTIALS_RELATIVE_URI",
    "AWS_CONTAINER_CREDENTIALS_FULL_URI",
    "AWS_EC2_METADATA_DISABLED",
)

# ---------------------------------------------------------------------------
# Frozen specification constants (00_scope_and_acceptance.md & 02_aws_batch_spec.md)
# ---------------------------------------------------------------------------

FROZEN_BIOPROJECT = "PRJNA747117"
FROZEN_EXPECTED_PAIRS = 500_000
FROZEN_ASSEMBLIES = (
    ("GCF_020181455.1", "genomes/GCF_020181455.1.fna"),
    ("GCF_020353915.1", "genomes/nested/GCF_020353915.1.fna"),
)
FROZEN_SAMPLES = (
    ("mock A", "SRR17380241", "reads/SRR17380241_R1.fastq.gz", "reads/SRR17380241_R2.fastq.gz"),
    ("mock-B", "SRR17380242", "reads/SRR17380242_R1.fastq.gz", "reads/SRR17380242_R2.fastq.gz"),
    ("mock.C", "SRR17380243", "reads/SRR17380243_R1.fastq.gz", "reads/SRR17380243_R2.fastq.gz"),
)

# Eight distinct helpers invoked by pipeline processes in cloud execution (§2 B1)
CLOUD_TRACKED_HELPERS = (
    "edgelist_to_clusters.py",
    "append_geneid_to_prodigal_gff.py",
    "tethys-build-manifest.py",
    "tethys-preprocess.py",
    "tethys-index.py",
    "tethys-profile-taxonomy.py",
    "tethys-profile-pathway.py",
    "tethys-merge.py",
)
KOFAM_DOWNLOADER_HELPER = "tethys-download-kofam-db.py"
HELPER_USING_PROCESSES = (
    "CLUSTER_SKANI",
    "PRODIGAL_PYRO",
    "BUILD_MANIFEST",
    "TETHYS_PREPROCESS",
    "TETHYS_INDEX",
    "PROFILE_TAX",
    "PROFILE_FUNC",
    "MERGE_ARTIFACTS",
)

# Active 11-process resource contract at default T=8, K=2 (§3)
# (image_group, cpus, memory_mib, time_hours)
AWS_PROCESS_CONTRACT: dict[str, tuple[str, int, int, int]] = {
    "CLUSTER_SKANI": ("build", 8, 8192, 12),
    "PRODIGAL_PYRO": ("build", 8, 8192, 2),
    "VERIFY_KOFAM_DB": ("build", 1, 1024, 1),
    "KOFAM_SCAN": ("build", 2, 8192, 6),
    "CONCAT_KOFAM": ("build", 2, 2048, 1),
    "BUILD_MANIFEST": ("build", 1, 2048, 1),
    "TETHYS_PREPROCESS": ("tethys", 4, 8192, 4),
    "TETHYS_INDEX": ("tethys", 8, 16384, 24),
    "PROFILE_TAX": ("tethys", 8, 8192, 4),
    "PROFILE_FUNC": ("tethys", 8, 12288, 6),
    "MERGE_ARTIFACTS": ("tethys", 4, 6144, 2),
}

# Baseline local resource contract from nextflow.config:32-43
LOCAL_PROCESS_CONTRACT: dict[str, tuple[int, int, int | None]] = {
    "CLUSTER_SKANI": (8, 8192, 12),
    "PRODIGAL_PYRO": (8, 8192, None),
    "KOFAM_SCAN": (2, 8192, None),
    "CONCAT_KOFAM": (2, 2048, None),
    "BUILD_MANIFEST": (1, 2048, None),
    "TETHYS_PREPROCESS": (4, 8192, None),
    "TETHYS_INDEX": (8, 16384, 24),
    "PROFILE_TAX": (8, 8192, None),
    "PROFILE_FUNC": (8, 12288, None),
    "MERGE_ARTIFACTS": (4, 6144, None),
}

ALLOWED_EC2_SHAPES = ("m6i.2xlarge", "m6a.2xlarge")
MIN_IDLE_REGISTERED_CPU_UNITS = 8192
MIN_IDLE_REGISTERED_MEMORY_MIB = 16384
DEFAULT_VALIDATION_ROOT_GIB = 200
MIN_FREE_SPACE_FRACTION = 0.25

CONTINUOUS_ATOL = 1e-5
CONTINUOUS_RTOL = 1e-4
SALMON_TOLERANCES = {"number_of_reads": (0.012, 0.002), "tpm": (0.53, 0.037)}
SALMON_READ_MASS_ATOL = 0.008
SALMON_MIN_SPEARMAN = 0.9999

SALMON_INDEX_EXPECTED_FILES = (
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

EXPECTED_NC_FULL = frozenset(
    {
        "taxonomic_abundance.genomes.nc",
        "taxonomic_abundance.genome_clusters.nc",
        "feature.genomes.nc",
        "feature.genome_clusters.nc",
        "pathway.genomes.nc",
        "pathway.genome_clusters.nc",
    }
)
EXPECTED_NC_MINIMAL = frozenset(
    {
        "taxonomic_abundance.genomes.nc",
        "feature.genomes.nc",
    }
)

CHECKM2_CONTINUOUS_COLUMNS = frozenset(
    {
        "Completeness",
        "Contamination",
        "Coding_Density",
        "Average_Gene_Length",
        "GC_Content",
        "Completeness_Specific",
        "Completeness_General",
    }
)

SYLPH_CONTINUOUS_COLUMNS = frozenset(
    {
        "Taxonomic_abundance",
        "Sequence_abundance",
        "Adjusted_ANI",
        "True_cov",
        "Eff_cov",
        "Eff_lambda",
        "Median_cov",
        "Mean_cov_geq1",
        "Naive_ANI",
        "Km_cp",
    }
)
SYLPH_INTERVAL_COLUMNS = frozenset({"ANI_5-95_percentile", "Lambda_5-95_percentile"})

DISCRETE_PARQUET_PREFIXES = (
    "feature_prevalence.",
    "feature_prevalence-binary.",
)
DISCRETE_NC_VARS = frozenset({"prevalence", "prevalence-binary"})


# ---------------------------------------------------------------------------
# Environment & Nextflow helpers
# ---------------------------------------------------------------------------


def clean_offline_env(extra: dict[str, str] | None = None) -> dict[str, str]:
    """Return a copy of os.environ stripped of AWS credentials and locked offline."""
    env = {k: v for k, v in os.environ.items() if k not in AWS_CREDENTIAL_ENV_VARS}
    env["NXF_OFFLINE"] = "true"
    env["NXF_DISABLE_CHECK_LATEST"] = "true"
    env["NXF_PLUGINS_DEFAULT"] = "false"
    env["AWS_EC2_METADATA_DISABLED"] = "true"
    if extra:
        env.update(extra)
    return env


def run_nextflow_config_flat(
    project_path: Path,
    profile: str | None = None,
    cwd: Path | None = None,
    extra_args: list[str] | None = None,
    extra_env: dict[str, str] | None = None,
) -> subprocess.CompletedProcess[str]:
    cmd = ["nextflow", "config", str(project_path), "-flat"]
    if profile:
        cmd.extend(["-profile", profile])
    if extra_args:
        cmd.extend(extra_args)
    return subprocess.run(
        cmd,
        cwd=str(cwd or project_path),
        env=clean_offline_env(extra_env),
        text=True,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        timeout=120,
    )


def _decode_groovy_single_quoted(raw: str) -> str:
    """Decode single-quoted or triple-single-quoted Groovy string literals."""
    if raw.startswith("'''") and raw.endswith("'''") and len(raw) >= 6:
        inner = raw[3:-3]
    elif raw.startswith('"""') and raw.endswith('"""') and len(raw) >= 6:
        inner = raw[3:-3]
    elif len(raw) >= 2 and raw[0] == raw[-1] and raw[0] in {"'", '"'}:
        inner = raw[1:-1]
    else:
        return raw

    out: list[str] = []
    i = 0
    n = len(inner)
    escapes = {"n": "\n", "t": "\t", "r": "\r", "\\": "\\", "'": "'", '"': '"', "$": "$"}
    while i < n:
        ch = inner[i]
        if ch == "\\" and i + 1 < n and inner[i + 1] in escapes:
            out.append(escapes[inner[i + 1]])
            i += 2
        else:
            out.append(ch)
            i += 1
    return "".join(out)


def parse_nextflow_flat_config(text: str) -> dict[str, Any]:
    """Parse `nextflow config -flat` output including multiline quoted values."""
    entries: dict[str, Any] = {}
    lines = text.splitlines()
    idx = 0
    key_re = re.compile(r"^([A-Za-z0-9_.'\"|:\-\[\]/]+)\s*=\s*(.*)$")

    def _is_balanced_quote(val: str) -> bool:
        if val.startswith("'''"):
            return len(val) >= 6 and val.endswith("'''")
        if val.startswith('"""'):
            return len(val) >= 6 and val.endswith('"""')
        if val.startswith(("'", '"')):
            quote = val[0]
            if len(val) < 2 or not val.endswith(quote):
                return False
            # Count trailing backslashes before closing quote
            bs = 0
            pos = len(val) - 2
            while pos >= 1 and val[pos] == "\\":
                bs += 1
                pos -= 1
            return (bs % 2) == 0
        return True

    while idx < len(lines):
        line = lines[idx]
        stripped = line.strip()
        if not stripped or stripped.startswith("//") or stripped.startswith("#"):
            idx += 1
            continue
        match = key_re.match(line)
        if not match:
            idx += 1
            continue
        key, raw_val = match.group(1), match.group(2)
        while not _is_balanced_quote(raw_val) and idx + 1 < len(lines):
            idx += 1
            raw_val = raw_val + "\n" + lines[idx]
        idx += 1

        raw_stripped = raw_val.strip()
        if raw_stripped == "true":
            value: Any = True
        elif raw_stripped == "false":
            value = False
        elif raw_stripped == "null":
            value = None
        elif re.fullmatch(r"-?\d+", raw_stripped):
            value = int(raw_stripped)
        elif re.fullmatch(r"-?\d+\.\d+", raw_stripped):
            value = float(raw_stripped)
        elif raw_stripped.startswith(("'", '"')):
            value = _decode_groovy_single_quoted(raw_stripped)
        else:
            value = raw_stripped
        entries[key] = value
    return entries


def parse_memory_mib(raw: Any) -> int:
    """Convert Nextflow memory literals (e.g. '8 GB', '8.GB', '8192 MB', '8192 MiB') to MiB."""
    if isinstance(raw, int):
        return raw
    text = str(raw).strip()
    match = re.fullmatch(r"(\d+(?:\.\d+)?)\s*\.?\s*(B|KB|KiB|MB|MiB|GB|GiB|TB|TiB)", text, re.IGNORECASE)
    if not match:
        raise ValueError(f"Unrecognized memory specification: {raw!r}")
    amount = float(match.group(1))
    unit = match.group(2).lower()
    factors = {
        "b": 1 / (1024 * 1024),
        "kb": 1 / 1024,
        "kib": 1 / 1024,
        "mb": 1,
        "mib": 1,
        "gb": 1024,
        "gib": 1024,
        "tb": 1024 * 1024,
        "tib": 1024 * 1024,
    }
    return int(round(amount * factors[unit]))


def parse_duration_seconds(raw: Any) -> int:
    """Convert Nextflow duration literals (e.g. '12h', '30m', '24.h', '1d') to seconds."""
    if isinstance(raw, int):
        return raw
    text = str(raw).strip()
    total = 0.0
    matched = False
    for match in re.finditer(r"(\d+(?:\.\d+)?)\s*\.?\s*(d|day|days|h|hr|hour|hours|m|min|mins|minute|minutes|s|sec|secs|second|seconds)\b", text, re.IGNORECASE):
        matched = True
        val = float(match.group(1))
        unit = match.group(2).lower()
        if unit.startswith("d"):
            total += val * 86400
        elif unit.startswith("h"):
            total += val * 3600
        elif unit.startswith("m"):
            total += val * 60
        else:
            total += val
    if not matched:
        raise ValueError(f"Unrecognized duration specification: {raw!r}")
    return int(round(total))


def resolve_process_directives(flat_config: dict[str, Any], process_name: str) -> dict[str, Any]:
    """Resolve effective Nextflow process directives for `process_name` from flat config."""
    resolved: dict[str, Any] = {}
    selector_re = re.compile(r"^process\.(?:'([^']+)'|\"([^\"]+)\"|([^.]+))\.(.+)$")

    # Pass 1: default process.<directive>
    for key, val in flat_config.items():
        if key.startswith("process."):
            rest = key[len("process.") :]
            if "." not in rest and not rest.startswith(("'with", '"with', "withName:", "withLabel:")):
                resolved[rest] = val

    # Pass 2: withLabel matching process_name (all pipeline labels match process names)
    for key, val in flat_config.items():
        m = selector_re.match(key)
        if not m:
            continue
        selector = m.group(1) or m.group(2) or m.group(3)
        directive = m.group(4)
        if selector.startswith("withLabel:"):
            pattern = selector[len("withLabel:") :]
            if pattern == process_name or re.fullmatch(pattern, process_name):
                resolved[directive] = val

    # Pass 3: withName matching process_name (highest precedence)
    for key, val in flat_config.items():
        m = selector_re.match(key)
        if not m:
            continue
        selector = m.group(1) or m.group(2) or m.group(3)
        directive = m.group(4)
        if selector.startswith("withName:"):
            pattern = selector[len("withName:") :]
            if pattern == process_name or re.fullmatch(pattern, process_name):
                resolved[directive] = val

    return resolved


# ---------------------------------------------------------------------------
# Layer 1 validators: resource envelope, disk admission, Spot retry, trace counts
# ---------------------------------------------------------------------------


def validate_queue_resource_envelope(
    process_resources: dict[str, tuple[int, int]],
    *,
    max_vcpus: int = 8,
    registered_cpu_units: int = MIN_IDLE_REGISTERED_CPU_UNITS,
    registered_memory_mib: int = MIN_IDLE_REGISTERED_MEMORY_MIB,
) -> list[str]:
    """Validate that every process fits the single-queue EC2 envelope (§3)."""
    errors: list[str] = []
    if registered_cpu_units < MIN_IDLE_REGISTERED_CPU_UNITS:
        errors.append(
            f"Idle worker registered CPU units {registered_cpu_units} < required {MIN_IDLE_REGISTERED_CPU_UNITS}"
        )
    if registered_memory_mib < MIN_IDLE_REGISTERED_MEMORY_MIB:
        errors.append(
            f"Idle worker registered memory {registered_memory_mib} MiB < required {MIN_IDLE_REGISTERED_MEMORY_MIB} MiB"
        )
    max_schedulable_vcpus = min(max_vcpus, registered_cpu_units // 1024)
    for proc, (cpus, mem_mib) in sorted(process_resources.items()):
        if cpus > max_schedulable_vcpus:
            errors.append(
                f"Process {proc} requests {cpus} vCPU, exceeding queue envelope {max_schedulable_vcpus} vCPU"
            )
        if mem_mib > registered_memory_mib:
            errors.append(
                f"Process {proc} requests {mem_mib} MiB, exceeding queue envelope {registered_memory_mib} MiB"
            )
    return errors


def compute_required_root_volume_gib(
    ami_gib: float,
    unpacked_images_gib: float,
    logs_cache_gib: float,
    max_concurrent_task_scratch_gib: float,
    reserve_free_fraction: float = MIN_FREE_SPACE_FRACTION,
) -> int:
    """Compute required root gp3 volume size in GiB per §3 disk admission formula."""
    if not (0.0 < reserve_free_fraction < 1.0):
        raise ValueError("reserve_free_fraction must be strictly between 0 and 1")
    used_gib = ami_gib + unpacked_images_gib + logs_cache_gib + max_concurrent_task_scratch_gib
    return int(math.ceil(used_gib / (1.0 - reserve_free_fraction)))


def evaluate_aws_batch_retry_policy(
    *,
    max_spot_attempts: int,
    process_error_strategy: str,
    process_max_retries: int,
    attempt_number: int,
    status_reason: str,
    exit_code: int | None,
    attempt_duration_seconds: int,
) -> str:
    """Evaluate bounded AWS Batch failure policy from §3 & Nextflow 26.04.4 AwsBatchTaskHandler."""
    if attempt_duration_seconds < 60:
        raise ValueError(f"attemptDurationSeconds must be >= 60, got {attempt_duration_seconds}")
    if process_error_strategy != "terminate" or process_max_retries != 0:
        raise ValueError(
            f"AWS Batch requires errorStrategy='terminate' and maxRetries=0, "
            f"got {process_error_strategy!r} / {process_max_retries}"
        )
    if max_spot_attempts <= 0:
        return "EXIT"
    # Pinned 26.04.4 AwsBatchTaskHandler retries only on 'Host EC2*' reason up to total attempts.
    if status_reason.startswith("Host EC2") and attempt_number < max_spot_attempts:
        return "RETRY"
    return "EXIT"


def expected_logical_task_counts(
    mode: str,
    *,
    n_genomes: int = 2,
    n_samples: int = 3,
    skip_checkm2: bool = True,
) -> dict[str, int]:
    """Return exact expected logical process counts per §6 matrix item #2."""
    build_counts: dict[str, int] = {
        "CLUSTER_SKANI": 1,
        "PRODIGAL_PYRO": n_genomes,
        "VERIFY_KOFAM_DB": 1,
        "KOFAM_SCAN": n_genomes,
        "CONCAT_KOFAM": 1,
        "BUILD_MANIFEST": 1,
        "TETHYS_PREPROCESS": 1,
        "TETHYS_INDEX": 1,
    }
    if not skip_checkm2:
        build_counts["VERIFY_CHECKM2_DB"] = 1
        build_counts["CHECKM2"] = 1

    profile_counts: dict[str, int] = {
        "PROFILE_TAX": n_samples,
        "PROFILE_FUNC": n_samples,
        "MERGE_ARTIFACTS": 1,
    }

    if mode == "build":
        return build_counts
    if mode == "profile":
        return profile_counts
    if mode == "merge":
        return {"MERGE_ARTIFACTS": 1}
    if mode == "all":
        merged = dict(build_counts)
        merged.update(profile_counts)
        return merged
    raise ValueError(f"Unsupported mode: {mode!r}")


@dataclass(frozen=True)
class TraceRecord:
    process: str
    tag: str
    full_name: str
    status: str
    exit_code: str
    task_id: str = ""
    native_id: str = ""
    attempt: int | None = None
    input_name: str = ""


def parse_nextflow_trace(trace_text: str, work_dir: Path | None = None) -> list[TraceRecord]:
    """Parse Nextflow `-with-trace` TSV rows into TraceRecord objects."""
    reader = csv.DictReader(trace_text.splitlines(), delimiter="\t")
    records: list[TraceRecord] = []
    for row in reader:
        full_name = (row.get("name") or "").strip()
        if not full_name:
            continue
        match = re.match(r"^(?:.*:)?([A-Z0-9_]+)(?:\s+\((.*)\))?$", full_name)
        if not match:
            raise ValueError(f"Cannot parse process name from trace entry: {full_name!r}")
        # Default traces omit attempt. The staged FAA identifies a scan across retries.
        input_name = ""
        task_hash = row.get("hash", "")
        if work_dir and match.group(1) == "KOFAM_SCAN" and re.fullmatch(r"[0-9a-f]+/[0-9a-f]+", task_hash):
            inputs = list(work_dir.glob(f"{task_hash}*/*.faa"))
            if len(inputs) == 1:
                input_name = inputs[0].name
        records.append(
            TraceRecord(
                process=match.group(1),
                tag=match.group(2) or "",
                full_name=full_name,
                status=(row.get("status") or "").strip(),
                exit_code=(row.get("exit") or "").strip(),
                task_id=(row.get("task_id") or "").strip(),
                native_id=(row.get("native_id") or "").strip(),
                attempt=int(row["attempt"]) if row.get("attempt", "").isdigit() else None,
                input_name=input_name,
            )
        )
    return records


def validate_trace_logical_tasks(
    records: list[TraceRecord],
    *,
    mode: str,
    n_genomes: int = 2,
    expected_samples: tuple[str, ...] = ("mock A", "mock-B", "mock.C"),
    skip_checkm2: bool = True,
    expect_all_cached: bool = False,
) -> list[str]:
    """Validate logical task counts, sample multiplicity, and cache states from a trace."""
    errors: list[str] = []
    # Each success is a logical completion, even if several inputs share its tag.
    # Consume a preceding failure only with retry evidence. Never erase a terminal failure.
    final = []
    failures = []
    for rec in records:
        for i, prev in enumerate(failures):
            if prev.full_name != rec.full_name:
                continue
            if prev.input_name and rec.input_name and prev.input_name != rec.input_name:
                continue
            if rec.attempt is not None:
                retry = rec.attempt == (prev.attempt or 1) + 1
            else:
                retry = (rec.process != "KOFAM_SCAN" or bool(rec.input_name and rec.input_name == prev.input_name)
                         or bool(rec.task_id and rec.task_id == prev.task_id))
            if retry:
                failures.pop(i)
                break
        if rec.status == "FAILED":
            failures.append(rec)
        else:
            final.append(rec)
    final.extend(failures)
    counts = Counter(rec.process for rec in final)
    expected = expected_logical_task_counts(
        mode,
        n_genomes=n_genomes,
        n_samples=len(expected_samples),
        skip_checkm2=skip_checkm2,
    )
    if dict(counts) != expected:
        errors.append(f"Logical task counts mismatch: got {dict(counts)}, expected {expected}")

    if skip_checkm2:
        for forbidden in ("VERIFY_CHECKM2_DB", "CHECKM2"):
            if counts.get(forbidden, 0) != 0:
                errors.append(f"Expected zero {forbidden} tasks when skip_checkm2=True")

    if mode in {"profile", "all"}:
        for branch in ("PROFILE_TAX", "PROFILE_FUNC"):
            seen_tags = sorted(rec.tag for rec in final if rec.process == branch)
            if seen_tags != sorted(expected_samples):
                errors.append(
                    f"{branch} sample tags mismatch (possible channel exhaustion): "
                    f"got {seen_tags}, expected {sorted(expected_samples)}"
                )

    for rec in final:
        if expect_all_cached:
            if mode == "merge" and rec.process == "MERGE_ARTIFACTS":
                if rec.status != "COMPLETED":
                    errors.append(
                        f"Standalone merge must not be cached under -resume; got {rec.status}"
                    )
            elif rec.status != "CACHED":
                errors.append(f"Expected CACHED for {rec.full_name} under unchanged -resume, got {rec.status}")
        else:
            if rec.status not in {"COMPLETED", "CACHED"}:
                errors.append(f"Task {rec.full_name} did not succeed: status={rec.status!r}")

    return errors


# ---------------------------------------------------------------------------
# B1 helper-lookup parent-to-child (.command.run -> bash .command.sh) harness
# ---------------------------------------------------------------------------


def make_reference_b1_before_script(project_dir: Path) -> str:
    """Reference Bash beforeScript encoding the §2 B1 helper lookup contract."""
    quoted_bin = shlex.quote(str(project_dir / "bin"))
    tracked_cases = "|".join(CLOUD_TRACKED_HELPERS + (KOFAM_DOWNLOADER_HELPER,))
    return f"""
export _TETHYS_PROJECT_BIN={quoted_bin}
python() {{
  if [ "$#" -ge 1 ]; then
    case "$1" in
      "$_TETHYS_PROJECT_BIN"/*)
        _tethys_helper="${{1#$_TETHYS_PROJECT_BIN/}}"
        case "$_tethys_helper" in
          {tracked_cases})
            shift
            command python "/opt/tethys/bin/$_tethys_helper" "$@"
            return $?
            ;;
        esac
        ;;
    esac
  fi
  command python "$@"
}}
export -f python
export PYTHONPATH="/opt/tethys${{PYTHONPATH:+:$PYTHONPATH}}"
""".strip()


def run_b1_parent_to_child_contract(
    before_script: str,
    project_dir: Path,
) -> dict[str, Any]:
    """Execute `before_script` in a parent `.command.run` that launches `bash .command.sh`.

    Verifies:
    - `project_dir` (which contains spaces) does NOT exist on disk during execution.
    - All 8 cloud helpers and the downloader (separately) rewrite to `/opt/tethys/bin/<name>`.
    - Both `export PYTHONPATH="<projectDir>:${PYTHONPATH:-}"` and inline
      `PYTHONPATH="<projectDir>:${PYTHONPATH:-}" python ...` keep `/opt/tethys` importable.
    - Stdin heredoc (`python <<'PY'`), `-c`, `-m`, and unrelated scripts pass through untouched.
    """
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp = Path(tmpdir).resolve()
        opt_tethys = tmp / "fake_opt_tethys"
        (opt_tethys / "bin").mkdir(parents=True)
        (opt_tethys / "tethys").mkdir(parents=True)
        (opt_tethys / "tethys" / "__init__.py").write_text("MARKER = 'imported-from-opt-tethys'\n")

        for helper in CLOUD_TRACKED_HELPERS + (KOFAM_DOWNLOADER_HELPER,):
            (opt_tethys / "bin" / helper).write_text(
                "import os, sys, json\n"
                "import tethys\n"
                "print(json.dumps({'helper': os.path.basename(__file__), 'marker': tethys.MARKER, 'args': sys.argv[1:]}))\n"
            )

        unrelated = tmp / "unrelated script.py"
        unrelated.write_text(
            "import json, sys\n"
            "print(json.dumps({'unrelated': True, 'args': sys.argv[1:]}))\n"
        )

        spy_log = tmp / "spy_invocations.jsonl"
        spy_bin = tmp / "spy_bin"
        spy_bin.mkdir()
        spy_python = spy_bin / "python"
        spy_python.write_text(
            f"#!{sys.executable}\n"
            "import json, os, subprocess, sys\n"
            f"REAL_PY = {sys.executable!r}\n"
            f"OPT_TETHYS = {str(opt_tethys)!r}\n"
            f"LOG_PATH = {str(spy_log)!r}\n"
            "raw_argv = sys.argv[1:]\n"
            "raw_pp = os.environ.get('PYTHONPATH', '')\n"
            "stdin_data = None\n"
            "if not sys.stdin.isatty():\n"
            "    stdin_data = sys.stdin.read()\n"
            "with open(LOG_PATH, 'a') as fh:\n"
            "    fh.write(json.dumps({'argv': raw_argv, 'pythonpath': raw_pp, 'stdin': stdin_data}) + '\\n')\n"
            "mapped_argv = []\n"
            "for item in raw_argv:\n"
            "    if item.startswith('/opt/tethys/'):\n"
            "        mapped_argv.append(OPT_TETHYS + item[len('/opt/tethys'):])\n"
            "    else:\n"
            "        mapped_argv.append(item)\n"
            "env = dict(os.environ)\n"
            "if raw_pp:\n"
            "    parts = [OPT_TETHYS if p == '/opt/tethys' else p for p in raw_pp.split(os.pathsep)]\n"
            "    env['PYTHONPATH'] = os.pathsep.join(parts)\n"
            "proc = subprocess.run([REAL_PY, *mapped_argv], input=stdin_data, text=True, env=env)\n"
            "sys.exit(proc.returncode)\n"
        )
        spy_python.chmod(0o755)

        quoted_proj = shlex.quote(str(project_dir))
        quoted_unrelated = shlex.quote(str(unrelated))

        child_lines = [
            "set -euo pipefail",
            f"PROJ={quoted_proj}",
            # 1. All 8 cloud helpers with arguments containing spaces and empty string
        ]
        for helper in CLOUD_TRACKED_HELPERS:
            child_lines.append(f'python "$PROJ/bin/{helper}" --arg "val with spaces" ""')

        # 2. Inline PYTHONPATH assignment on helper call (spaces in projectDir)
        child_lines.append(
            'PYTHONPATH="$PROJ:${PYTHONPATH:-}" python "$PROJ/bin/tethys-preprocess.py" --inline-pp "sample A"'
        )
        # 3. Exported PYTHONPATH prefix (exact pattern of tethys_preprocess/index/profile/merge modules)
        child_lines.append('export PYTHONPATH="$PROJ:${PYTHONPATH:-}"')
        child_lines.append('python "$PROJ/bin/tethys-index.py" --exported-pp "index dir"')
        # 4. Downloader lookup tested separately
        child_lines.append(f'python "$PROJ/bin/{KOFAM_DOWNLOADER_HELPER}" --outdir "db dir"')
        # 5. Stdin heredoc (as in cluster_skani / concat_kofam / build_manifest)
        child_lines.append("python <<'PY'\nimport tethys\nprint('STDIN_OK:' + tethys.MARKER)\nPY")
        # 6. -c invocation (as in verify_kofam_db / kofam_scan)
        child_lines.append('python -c "import sys; print(\'DASH_C_OK:\' + sys.argv[1])" "arg with space"')
        # 7. -m invocation (as in prodigal_pyro / kofam_scan)
        child_lines.append('printf \'{"k": 1}\' | python -m json.tool >/dev/null')
        # 8. Unrelated script must NOT be rewritten
        child_lines.append(f'python {quoted_unrelated} --keep "unchanged arg"')

        work = tmp / "task_work"
        work.mkdir()
        (work / ".command.sh").write_text("\n".join(child_lines) + "\n")
        (work / ".command.run").write_text(
            "#!/usr/bin/env bash\n"
            "set -euo pipefail\n"
            f"{before_script}\n"
            "bash .command.sh\n"
        )
        (work / ".command.run").chmod(0o755)

        # Guarantee driver checkout path does NOT exist during execution.
        assert not project_dir.exists(), f"Driver checkout path must not exist: {project_dir}"

        env = clean_offline_env({"PATH": f"{spy_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}"})
        env.pop("PYTHONPATH", None)
        result = subprocess.run(
            ["bash", ".command.run"],
            cwd=str(work),
            env=env,
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            timeout=60,
        )
        invocations = []
        if spy_log.is_file():
            for line in spy_log.read_text().splitlines():
                if line.strip():
                    invocations.append(json.loads(line))
        return {
            "returncode": result.returncode,
            "stdout": result.stdout,
            "invocations": invocations,
        }


# ---------------------------------------------------------------------------
# Frozen fixture & reference lock validator (§4)
# ---------------------------------------------------------------------------


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            digest.update(chunk)
    return digest.hexdigest()


def sha256_gzip_uncompressed(path: Path) -> str:
    digest = hashlib.sha256()
    with gzip.open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 16), b""):
            digest.update(chunk)
    return digest.hexdigest()


def inspect_gzip_header(path: Path) -> dict[str, Any]:
    """Validate gzip magic, FNAME flag, and mtime bytes (§4 gzip without name/mtime metadata)."""
    with path.open("rb") as fh:
        header = fh.read(10)
    if len(header) < 10 or header[:2] != b"\x1f\x8b":
        raise ValueError(f"File is not a valid gzip stream: {path}")
    flags = header[3]
    mtime = int.from_bytes(header[4:8], "little")
    has_fname = bool(flags & 0x08)
    return {"flags": flags, "mtime": mtime, "has_fname": has_fname}


def _normalize_fastq_read_id(header_line: str) -> str:
    if not header_line.startswith("@"):
        raise ValueError(f"Invalid FASTQ header line: {header_line!r}")
    token = header_line[1:].strip().split()[0]
    if token.endswith("/1") or token.endswith("/2"):
        token = token[:-2]
    return token


def validate_paired_fastq_gz(
    r1_path: Path,
    r2_path: Path,
    *,
    expected_pairs: int = FROZEN_EXPECTED_PAIRS,
    require_deterministic_gzip: bool = True,
) -> dict[str, Any]:
    """Validate gzip integrity, deterministic header, mate-ID agreement, and exact pair count."""
    for p in (r1_path, r2_path):
        info = inspect_gzip_header(p)
        if require_deterministic_gzip:
            if info["has_fname"]:
                raise ValueError(f"Gzip header contains FNAME metadata (must use gzip -n): {p}")
            if info["mtime"] != 0:
                raise ValueError(f"Gzip header contains non-zero mtime ({info['mtime']}): {p}")

    pair_count = 0
    with gzip.open(r1_path, "rt", encoding="ascii") as f1, gzip.open(r2_path, "rt", encoding="ascii") as f2:
        while True:
            h1 = f1.readline()
            h2 = f2.readline()
            if not h1 and not h2:
                break
            if bool(h1) != bool(h2):
                raise ValueError(f"Paired FASTQ length mismatch between {r1_path.name} and {r2_path.name}")
            s1, p1, q1 = f1.readline(), f1.readline(), f1.readline()
            s2, p2, q2 = f2.readline(), f2.readline(), f2.readline()
            if not (s1 and p1 and q1 and s2 and p2 and q2):
                raise ValueError(f"Truncated FASTQ record at pair {pair_count + 1}")
            id1 = _normalize_fastq_read_id(h1)
            id2 = _normalize_fastq_read_id(h2)
            if id1 != id2:
                raise ValueError(f"Mate ID mismatch at record {pair_count + 1}: {id1!r} != {id2!r}")
            if not p1.startswith("+") or not p2.startswith("+"):
                raise ValueError(f"Missing '+' separator at record {pair_count + 1}")
            if len(s1.rstrip("\r\n")) == 0 or len(s1.rstrip("\r\n")) != len(q1.rstrip("\r\n")):
                raise ValueError(f"Invalid R1 sequence/quality lengths at record {pair_count + 1}")
            if len(s2.rstrip("\r\n")) == 0 or len(s2.rstrip("\r\n")) != len(q2.rstrip("\r\n")):
                raise ValueError(f"Invalid R2 sequence/quality lengths at record {pair_count + 1}")
            pair_count += 1

    if pair_count != expected_pairs:
        raise ValueError(
            f"Expected exactly {expected_pairs} read pairs for {r1_path.name}/{r2_path.name}, found {pair_count}"
        )

    return {
        "pairs": pair_count,
        "r1_size": r1_path.stat().st_size,
        "r2_size": r2_path.stat().st_size,
        "r1_sha256_gz": sha256_file(r1_path),
        "r2_sha256_gz": sha256_file(r2_path),
        "r1_sha256_raw": sha256_gzip_uncompressed(r1_path),
        "r2_sha256_raw": sha256_gzip_uncompressed(r2_path),
    }


def validate_frozen_fixture_directory(
    fixture_dir: Path,
    *,
    expected_pairs: int = FROZEN_EXPECTED_PAIRS,
    expected_manifest: dict[str, Any] | None = None,
    require_deterministic_gzip: bool = True,
) -> dict[str, Any]:
    """Validate a materialized PRJNA747117 frozen fixture and return its lock manifest."""
    fixture_dir = Path(fixture_dir)
    assemblies_manifest: dict[str, dict[str, Any]] = {}
    seen_assembly_hashes: set[str] = set()

    for genome_id, rel_path in FROZEN_ASSEMBLIES:
        fa_path = fixture_dir / rel_path
        if not fa_path.is_file():
            raise FileNotFoundError(f"Missing frozen assembly {genome_id}: {fa_path}")
        raw_head = fa_path.read_bytes()[:2]
        if raw_head == b"\x1f\x8b":
            raise ValueError(f"Frozen assembly must be uncompressed FASTA, found gzip: {fa_path}")
        first_line = fa_path.read_text(encoding="utf-8", errors="replace").splitlines()
        if not first_line or not first_line[0].startswith(">"):
            raise ValueError(f"Invalid FASTA header in {fa_path}")
        digest = sha256_file(fa_path)
        if digest in seen_assembly_hashes:
            raise ValueError(f"Duplicate assembly content detected for {genome_id}")
        seen_assembly_hashes.add(digest)
        assemblies_manifest[genome_id] = {
            "relative_path": rel_path,
            "size": fa_path.stat().st_size,
            "sha256": digest,
        }

    sheet_path = fixture_dir / "samplesheet.csv"
    if not sheet_path.is_file():
        raise FileNotFoundError(f"Missing frozen samplesheet: {sheet_path}")
    with sheet_path.open(newline="", encoding="utf-8") as fh:
        rows = list(csv.reader(fh))
    if not rows or rows[0] != ["sample_id", "fastq_1", "fastq_2"]:
        raise ValueError(f"Samplesheet header must be ['sample_id', 'fastq_1', 'fastq_2'], got {rows[:1]}")
    expected_rows = [[sid, r1, r2] for sid, _run, r1, r2 in FROZEN_SAMPLES]
    if rows[1:] != expected_rows:
        raise ValueError(f"Samplesheet rows do not match frozen table order: got {rows[1:]}, expected {expected_rows}")

    samples_manifest: dict[str, dict[str, Any]] = {}
    seen_fastq_paths: set[Path] = set()
    seen_fastq_raw_hashes: set[str] = set()
    for sample_id, run_acc, r1_rel, r2_rel in FROZEN_SAMPLES:
        r1 = fixture_dir / r1_rel
        r2 = fixture_dir / r2_rel
        for p in (r1, r2):
            if not p.is_file():
                raise FileNotFoundError(f"Missing FASTQ for sample {sample_id!r}: {p}")
            resolved = p.resolve()
            if resolved in seen_fastq_paths:
                raise ValueError(f"Duplicate FASTQ file identity detected: {p}")
            seen_fastq_paths.add(resolved)
        stats = validate_paired_fastq_gz(
            r1,
            r2,
            expected_pairs=expected_pairs,
            require_deterministic_gzip=require_deterministic_gzip,
        )
        for h in (stats["r1_sha256_raw"], stats["r2_sha256_raw"]):
            if h in seen_fastq_raw_hashes:
                raise ValueError(f"Duplicate FASTQ content hash across fixture files for {sample_id!r}")
            seen_fastq_raw_hashes.add(h)
        samples_manifest[sample_id] = {
            "run_accession": run_acc,
            "fastq_1": r1_rel,
            "fastq_2": r2_rel,
            **stats,
        }

    manifest = {
        "bioproject": FROZEN_BIOPROJECT,
        "samplesheet_sha256": sha256_file(sheet_path),
        "assemblies": assemblies_manifest,
        "samples": samples_manifest,
    }

    if expected_manifest is not None:
        if manifest != expected_manifest:
            raise AssertionError(f"Frozen fixture manifest mismatch:\ngot={manifest}\nexpected={expected_manifest}")

    return manifest


def validate_frozen_reference_lock(
    *,
    kofam_dir: Path | None = None,
    checkm2_dmnd: Path | None = None,
    pathway_db: Path | None = None,
) -> dict[str, Any]:
    """Validate frozen reference databases and explicitly refuse `.stub` directories (§4)."""
    lock: dict[str, Any] = {}
    if kofam_dir is not None:
        if (kofam_dir / ".stub").exists():
            raise ValueError(f"Refusing to freeze KOfam stub directory containing .stub: {kofam_dir}")
        ko_list = kofam_dir / "ko_list"
        archive = kofam_dir / "profiles.tar.gz"
        profiles_dir = kofam_dir / "profiles"
        if not ko_list.is_file() or ko_list.stat().st_size == 0:
            raise ValueError(f"KOfam ko_list missing or empty in {kofam_dir}")
        if not archive.is_file() and not (profiles_dir.is_dir() and any(profiles_dir.glob("*.hmm"))):
            raise ValueError(f"KOfam profiles.tar.gz or non-empty profiles/ missing in {kofam_dir}")
        lock["kofam"] = {
            "ko_list_sha256": sha256_file(ko_list),
            "profiles_archive_sha256": sha256_file(archive) if archive.is_file() else None,
        }
    if checkm2_dmnd is not None:
        if not checkm2_dmnd.is_file() or checkm2_dmnd.suffix != ".dmnd" or checkm2_dmnd.stat().st_size == 0:
            raise ValueError(f"CheckM2 .dmnd missing or invalid: {checkm2_dmnd}")
        lock["checkm2"] = {"dmnd_name": checkm2_dmnd.name, "sha256": sha256_file(checkm2_dmnd)}
    if pathway_db is not None:
        if not pathway_db.is_file() or pathway_db.stat().st_size == 0:
            raise ValueError(f"Pathway DB missing or empty: {pathway_db}")
        lock["pathway_db"] = {"name": pathway_db.name, "sha256": sha256_file(pathway_db)}
    return lock


# ---------------------------------------------------------------------------
# Layer 2 Functional Equivalence Comparators (§6)
# ---------------------------------------------------------------------------


@dataclass
class ComparisonReport:
    mismatches: list[str] = field(default_factory=list)
    normalized_fields: list[str] = field(default_factory=list)
    checked_files: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return not self.mismatches


def _is_nan(value: Any) -> bool:
    try:
        return math.isnan(float(value))
    except (TypeError, ValueError):
        return False


def _is_inf(value: Any) -> bool:
    try:
        return math.isinf(float(value))
    except (TypeError, ValueError):
        return False


def compare_continuous_value(golden: float, candidate: float, label: str = "") -> str | None:
    """Compare a single continuous scalar per §6: abs(c - g) <= 1e-5 + 1e-4 * abs(g)."""
    g = float(golden)
    c = float(candidate)
    if math.isnan(g) or math.isnan(c):
        if math.isnan(g) and math.isnan(c):
            return None
        return f"{label}: NaN mismatch (golden={g!r}, candidate={c!r})"
    if math.isinf(g) or math.isinf(c):
        if math.isinf(g) and math.isinf(c) and math.copysign(1.0, g) == math.copysign(1.0, c):
            return None
        return f"{label}: Inf mismatch (golden={g!r}, candidate={c!r})"
    tol = CONTINUOUS_ATOL + CONTINUOUS_RTOL * abs(g)
    if abs(c - g) > tol:
        return f"{label}: continuous diff {abs(c - g):.3e} > tol {tol:.3e} (golden={g!r}, candidate={c!r})"
    return None


def compare_discrete_value(golden: Any, candidate: Any, label: str = "") -> str | None:
    """Compare discrete counts/flags exactly even when stored as floats (§6)."""
    if isinstance(golden, bool) or isinstance(candidate, bool):
        if golden is candidate:
            return None
        return f"{label}: boolean mismatch (golden={golden!r}, candidate={candidate!r})"
    if isinstance(golden, (int, float)) and isinstance(candidate, (int, float)):
        g_nan = isinstance(golden, float) and math.isnan(golden)
        c_nan = isinstance(candidate, float) and math.isnan(candidate)
        if g_nan or c_nan:
            if g_nan and c_nan:
                return None
            return f"{label}: NaN mismatch in discrete field (golden={golden!r}, candidate={candidate!r})"
        if golden == candidate:
            return None
        return f"{label}: discrete mismatch (golden={golden!r}, candidate={candidate!r})"
    if str(golden) == str(candidate):
        return None
    return f"{label}: discrete mismatch (golden={golden!r}, candidate={candidate!r})"


def _open_text_maybe_gz(path: Path):
    if path.suffix == ".gz":
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def parse_fasta_records(path: Path) -> list[tuple[str, str]]:
    """Parse FASTA into list of (full_header_without_gt, unwrapped_sequence)."""
    records: list[tuple[str, str]] = []
    header: str | None = None
    seq_chunks: list[str] = []
    with _open_text_maybe_gz(path) as fh:
        for raw_line in fh:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq_chunks)))
                header = line[1:]
                seq_chunks = []
            else:
                seq_chunks.append(line)
    if header is not None:
        records.append((header, "".join(seq_chunks)))
    return records


def compare_fasta_files(golden: Path, candidate: Path, report: ComparisonReport, label: str) -> None:
    """Compare Pyrodigal records by stable key, coordinates, attributes, sequence and multiplicity."""
    def records(path: Path):
        rows = Counter()
        contigs = {}
        for header, sequence in parse_fasta_records(path):
            # Example: NZ_CP084021.1_2 # 1843 # 2286 # 1 # ID=2_2;partial=00;...
            match = re.match(r"^(\S+)_([0-9]+) # [0-9]+ # [0-9]+ # -?1 # ID=([0-9]+)_\2;", header)
            if match:
                contig, _, number = match.groups()
                if contigs.setdefault(contig, number) != number:
                    report.mismatches.append(f"{label}: inconsistent Pyrodigal ID prefix for {contig}")
                header = header[:match.start(3)] + contig + header[match.end(3):]
            rows[header, sequence] += 1
        if len(set(contigs.values())) != len(contigs):
            report.mismatches.append(f"{label}: Pyrodigal ID prefix shared by multiple contigs")
        return rows, contigs

    g_recs, g_contigs = records(golden)
    c_recs, c_contigs = records(candidate)
    if set(g_contigs.values()) != set(c_contigs.values()):
        report.mismatches.append(f"{label}: Pyrodigal ID prefixes are not a permutation")
    for contig in sorted(g_contigs.keys() & c_contigs.keys()):
        if g_contigs[contig] != c_contigs[contig]:
            report.normalized_fields.append(f"{label}[{contig}].ID prefix: {g_contigs[contig]} -> {c_contigs[contig]}")
    if g_recs != c_recs:
        report.mismatches.append(
            f"{label}: FASTA record mismatch (golden_total={sum(g_recs.values())}, "
            f"candidate_total={sum(c_recs.values())}, only_golden={len(g_recs - c_recs)}, "
            f"only_candidate={len(c_recs - g_recs)})"
        )


def _parse_gff_feature_rows(path: Path) -> list[tuple[str, int, int, str, str, tuple[str, ...]]]:
    rows: list[tuple[str, int, int, str, str, tuple[str, ...]]] = []
    with path.open("r", encoding="utf-8") as fh:
        for line in fh:
            stripped = line.rstrip("\r\n")
            if not stripped or stripped.startswith("#"):
                continue
            cols = stripped.split("\t")
            if len(cols) != 9:
                raise ValueError(f"Expected 9 GFF columns in {path}, got {len(cols)}: {stripped!r}")
            attrs = cols[8]
            id_match = re.search(r"(?:^|;)ID=([^;]+)", attrs)
            feat_id = id_match.group(1) if id_match else attrs
            rows.append((cols[0], int(cols[3]), int(cols[4]), cols[6], feat_id, tuple(cols)))
    rows.sort()
    return rows


def compare_gff_files(golden: Path, candidate: Path, report: ComparisonReport, label: str) -> None:
    g_rows = _parse_gff_feature_rows(golden)
    c_rows = _parse_gff_feature_rows(candidate)
    if g_rows != c_rows:
        report.mismatches.append(
            f"{label}: GFF feature rows differ (golden={len(g_rows)}, candidate={len(c_rows)})"
        )


def _resolve_locator(
    raw_locator: str,
    locator_map: dict[str, str],
    report: ComparisonReport,
    field_label: str,
) -> str:
    if raw_locator == "":
        return ""
    if raw_locator in locator_map:
        mapped = locator_map[raw_locator]
        if mapped != raw_locator:
            report.normalized_fields.append(f"{field_label}: {raw_locator} -> {mapped}")
        return mapped
    report.mismatches.append(f"{field_label}: unmapped locator {raw_locator!r}")
    return f"<UNMAPPED:{raw_locator}>"


def compare_cluster_tables(
    golden: Path,
    candidate: Path,
    golden_locator_map: dict[str, str],
    candidate_locator_map: dict[str, str],
    report: ComparisonReport,
    label: str,
) -> None:
    """Compare genome_clusters.tsv or representatives.tsv without renumbering clusters (§6)."""
    def _load(path: Path, loc_map: dict[str, str], side: str) -> tuple[list[str], Counter[tuple[str, ...]]]:
        with path.open("r", encoding="utf-8", newline="") as fh:
            rows = list(csv.reader(fh, delimiter="\t"))
        if not rows:
            return [], Counter()
        header = rows[0]
        path_idx = header.index("path") if "path" in header else None
        parsed: Counter[tuple[str, ...]] = Counter()
        for row in rows[1:]:
            row_copy = list(row)
            if path_idx is not None and path_idx < len(row_copy):
                row_copy[path_idx] = _resolve_locator(
                    row_copy[path_idx], loc_map, report, f"{label}[{side}].path"
                )
            parsed[tuple(row_copy)] += 1
        return header, parsed

    g_hdr, g_rows = _load(golden, golden_locator_map, "golden")
    c_hdr, c_rows = _load(candidate, candidate_locator_map, "candidate")
    if g_hdr != c_hdr:
        report.mismatches.append(f"{label}: header mismatch (golden={g_hdr}, candidate={c_hdr})")
        return
    if g_rows != c_rows:
        report.mismatches.append(
            f"{label}: cluster rows mismatch (only_golden={list((g_rows - c_rows).items())[:3]}, "
            f"only_candidate={list((c_rows - g_rows).items())[:3]})"
        )


def compare_kofam_tsv(golden: Path, candidate: Path, report: ComparisonReport, label: str) -> None:
    """Compare per-genome .kofam.tsv as exact multiset of parsed annotation rows (§6)."""
    def _load(path: Path) -> Counter[tuple[str, ...]]:
        rows: Counter[tuple[str, ...]] = Counter()
        with _open_text_maybe_gz(path) as fh:
            for raw in fh:
                line = raw.rstrip("\r\n")
                if not line or line.startswith("#"):
                    continue
                rows[tuple(line.split("\t"))] += 1
        return rows

    g_rows = _load(golden)
    c_rows = _load(candidate)
    if g_rows != c_rows:
        report.mismatches.append(
            f"{label}: KOfam annotation multiset mismatch (golden={sum(g_rows.values())}, "
            f"candidate={sum(c_rows.values())})"
        )


def compare_annotations_tsv_gz(golden: Path, candidate: Path, report: ComparisonReport, label: str) -> None:
    """Compare build/tethys/annotations.tsv.gz exact header and sorted multiset of pairs (§6)."""
    def _load(path: Path) -> tuple[str, Counter[tuple[str, str]]]:
        pairs: Counter[tuple[str, str]] = Counter()
        with _open_text_maybe_gz(path) as fh:
            header = fh.readline().rstrip("\r\n")
            for raw in fh:
                line = raw.rstrip("\r\n")
                if not line:
                    continue
                parts = line.split("\t")
                if len(parts) != 2:
                    raise ValueError(f"Expected 2 columns in {path}, got {parts!r}")
                pairs[(parts[0], parts[1])] += 1
        return header, pairs

    g_hdr, g_pairs = _load(golden)
    c_hdr, c_pairs = _load(candidate)
    if g_hdr != c_hdr or g_hdr != "id_gene\tid_feature":
        report.mismatches.append(f"{label}: header mismatch (golden={g_hdr!r}, candidate={c_hdr!r})")
        return
    if g_pairs != c_pairs:
        report.mismatches.append(
            f"{label}: gene-feature pair multiset mismatch (golden={sum(g_pairs.values())}, "
            f"candidate={sum(c_pairs.values())})"
        )


def compare_manifest_tsv(
    golden: Path,
    candidate: Path,
    golden_assembly_map: dict[str, str],
    candidate_assembly_map: dict[str, str],
    golden_cds_map: dict[str, str],
    candidate_cds_map: dict[str, str],
    report: ComparisonReport,
    label: str = "build/tethys/manifest.tsv",
) -> None:
    """Compare build/tethys/manifest.tsv resolving assembly and CDS locators to verified hashes (§6)."""
    def _load(path: Path, asm_map: dict[str, str], cds_map: dict[str, str], side: str) -> list[tuple[str, ...]]:
        rows: list[tuple[str, ...]] = []
        with path.open("r", encoding="utf-8") as fh:
            for line in fh:
                stripped = line.rstrip("\r\n")
                if not stripped:
                    continue
                cols = stripped.split("\t")
                if len(cols) not in {3, 4}:
                    report.mismatches.append(f"{label}[{side}]: expected 3 or 4 columns, got {len(cols)}")
                    return []
                asm_id = _resolve_locator(cols[1], asm_map, report, f"{label}[{side}].assembly")
                cds_id = _resolve_locator(cols[2], cds_map, report, f"{label}[{side}].cds")
                # Bind the manifest locator to the raw, per-run producer checksum.
                # Full record equivalence for that same genome is checked in build/prodigal.
                published = path.parents[1] / "prodigal" / (cols[0] + ".ffn")
                digest = sha256_file(published) if published.is_file() else None
                if digest is None or cds_id not in {digest, f"{cols[0]}:{digest}"}:
                    report.mismatches.append(f"{label}[{side}]: CDS checksum mismatch for {cols[0]}")
                cds_id = cols[0]
                if len(cols) == 4:
                    rows.append((cols[0], asm_id, cds_id, cols[3]))
                else:
                    rows.append((cols[0], asm_id, cds_id))
        rows.sort()
        return rows

    g_rows = _load(golden, golden_assembly_map, golden_cds_map, "golden")
    c_rows = _load(candidate, candidate_assembly_map, candidate_cds_map, "candidate")
    if g_rows != c_rows:
        report.mismatches.append(f"{label}: manifest rows differ (golden={g_rows}, candidate={c_rows})")


def _parse_feature_set(raw: str) -> frozenset[str]:
    parsed = ast.literal_eval(raw)
    if not isinstance(parsed, (set, frozenset, list, tuple)):
        raise ValueError(f"Expected set-like feature literal, got {raw!r}")
    return frozenset(str(x) for x in parsed)


def compare_preprocess_directory(
    golden_dir: Path,
    candidate_dir: Path,
    golden_assembly_map: dict[str, str],
    candidate_assembly_map: dict[str, str],
    report: ComparisonReport,
) -> None:
    """Compare build/tethys/preprocess/ outputs per §6."""
    # 1. cds.fasta.gz (header: >id_gene [id_genome=...][features=...])
    header_re = re.compile(r"^(\S+)\s+\[id_genome=([^\]]+)\]\[features=(.+)\]$")

    def _load_cds(path: Path) -> Counter[tuple[str, str, str, frozenset[str]]]:
        out: Counter[tuple[str, str, str, frozenset[str]]] = Counter()
        for hdr, seq in parse_fasta_records(path):
            m = header_re.match(hdr)
            if not m:
                raise ValueError(f"Unexpected preprocess CDS FASTA header: {hdr!r}")
            out[(m.group(1), seq, m.group(2), _parse_feature_set(m.group(3)))] += 1
        return out

    g_cds = _load_cds(golden_dir / "cds.fasta.gz")
    c_cds = _load_cds(candidate_dir / "cds.fasta.gz")
    if g_cds != c_cds:
        report.mismatches.append("build/tethys/preprocess/cds.fasta.gz: CDS records differ")

    # 2. feature_mapping.tsv.gz
    def _load_fm(path: Path) -> Counter[tuple[Any, ...]]:
        out: Counter[tuple[Any, ...]] = Counter()
        with _open_text_maybe_gz(path) as fh:
            for raw in fh:
                line = raw.rstrip("\r\n")
                if not line:
                    continue
                cols = line.split("\t")
                if len(cols) not in {3, 4}:
                    raise ValueError(f"Unexpected column count in {path}: {cols!r}")
                feats = _parse_feature_set(cols[1])
                key = (cols[0], feats, cols[2], cols[3] if len(cols) == 4 else None)
                out[key] += 1
        return out

    g_fm = _load_fm(golden_dir / "feature_mapping.tsv.gz")
    c_fm = _load_fm(candidate_dir / "feature_mapping.tsv.gz")
    if g_fm != c_fm:
        report.mismatches.append("build/tethys/preprocess/feature_mapping.tsv.gz: feature mappings differ")

    # 3. genomes.tsv.gz
    def _load_genomes(path: Path, asm_map: dict[str, str], side: str) -> Counter[tuple[str, str]]:
        out: Counter[tuple[str, str]] = Counter()
        with _open_text_maybe_gz(path) as fh:
            for raw in fh:
                line = raw.rstrip("\r\n")
                if not line:
                    continue
                gid, fp = line.split("\t", 1)
                asm_id = _resolve_locator(fp, asm_map, report, f"preprocess/genomes.tsv.gz[{side}]")
                out[(gid, asm_id)] += 1
        return out

    g_gen = _load_genomes(golden_dir / "genomes.tsv.gz", golden_assembly_map, "golden")
    c_gen = _load_genomes(candidate_dir / "genomes.tsv.gz", candidate_assembly_map, "candidate")
    if g_gen != c_gen:
        report.mismatches.append(f"build/tethys/preprocess/genomes.tsv.gz: retained genomes differ ({g_gen} vs {c_gen})")

    # 4. Optional lists: presence/absence and exact multiset must match
    for opt_name in ("genomes_excluded.list", "genes_missing_cds_sequences.list"):
        gp = golden_dir / opt_name
        cp = candidate_dir / opt_name
        if gp.is_file() != cp.is_file():
            report.mismatches.append(f"build/tethys/preprocess/{opt_name}: presence mismatch ({gp.is_file()} vs {cp.is_file()})")
        elif gp.is_file():
            g_lines = Counter(l.strip() for l in gp.read_text().splitlines() if l.strip())
            c_lines = Counter(l.strip() for l in cp.read_text().splitlines() if l.strip())
            if g_lines != c_lines:
                report.mismatches.append(f"build/tethys/preprocess/{opt_name}: ID multisets differ")

    # 5. md5hashes.json self-consistency + key inventory
    compare_md5_inventories(golden_dir, candidate_dir, report)


def validate_md5hashes_json(directory: Path, report: ComparisonReport, label: str) -> set[str]:
    """Verify md5hashes.json entries match actual file MD5s within `directory` (§6)."""
    md5_path = directory / "md5hashes.json"
    data = json.loads(md5_path.read_text(encoding="utf-8"))
    normalized_keys: set[str] = set()
    for raw_key, expected_md5 in data.items():
        p = Path(raw_key)
        prefix = Path("build", "tethys", directory.name)
        if ".." in p.parts:
            report.mismatches.append(f"{label}/md5hashes.json: invalid path {raw_key!r}")
            continue
        if p.is_relative_to(directory.resolve()):
            rel = p.relative_to(directory.resolve())
        elif p.is_absolute():
            # Absolute producer paths may refer to the task rather than the published copy.
            locations = [i for i in range(len(p.parts)) if p.parts[i:i + 3] == prefix.parts]
            if len(locations) != 1:
                report.mismatches.append(f"{label}/md5hashes.json: cannot resolve key {raw_key!r}")
                continue
            rel = Path(*p.parts[locations[0] + 3:])
        elif p.is_relative_to(prefix):
            rel = p.relative_to(prefix)
        else:
            rel = p
        target = directory / rel
        if rel.as_posix() in normalized_keys:
            report.mismatches.append(f"{label}/md5hashes.json: duplicate normalized key {rel}")
        normalized_keys.add(rel.as_posix())
        if rel.as_posix() != raw_key:
            report.normalized_fields.append(f"{label}/md5hashes.json: {raw_key} -> {rel.as_posix()}")
        if not target.is_file():
            report.mismatches.append(f"{label}/md5hashes.json: listed file missing: {rel.as_posix()}")
            continue
        actual_md5 = hashlib.md5(target.read_bytes()).hexdigest()
        if actual_md5 != expected_md5:
            report.mismatches.append(
                f"{label}/md5hashes.json: MD5 mismatch for {rel.as_posix()} "
                f"(recorded={expected_md5}, actual={actual_md5})"
            )
    return normalized_keys


def compare_md5_inventories(golden: Path, candidate: Path, report: ComparisonReport) -> None:
    def inventory(directory: Path, side: str) -> set[str] | None:
        if (directory / "md5hashes.json").is_file():
            return validate_md5hashes_json(directory, report, f"{directory.name}[{side}]")
        return None

    if inventory(golden, "golden") != inventory(candidate, "candidate"):
        report.mismatches.append(f"{golden.name}/md5hashes.json: key inventories differ")


def _read_pickle_gz(path: Path) -> Any:
    with gzip.open(path, "rb") as fh:
        return pickle.load(fh)


def compare_index_directory(
    golden_index: Path,
    candidate_index: Path,
    golden_assembly_map: dict[str, str],
    candidate_assembly_map: dict[str, str],
    report: ComparisonReport,
    *,
    expected_pathway_db_sha256: str | None = None,
) -> tuple[dict[str, str], dict[str, str]]:
    """Compare build/tethys/index/ and return per-run filepath->id_genome maps (§6)."""
    # 1. config.json (normalize ONLY timestamp, fasta_filepath, feature_mapping_filepath)
    g_cfg = json.loads((golden_index / "config.json").read_text(encoding="utf-8"))
    c_cfg = json.loads((candidate_index / "config.json").read_text(encoding="utf-8"))
    norm_keys = ("timestamp", "fasta_filepath", "feature_mapping_filepath")
    g_cfg_norm = dict(g_cfg)
    c_cfg_norm = dict(c_cfg)
    for k in norm_keys:
        if k in g_cfg_norm or k in c_cfg_norm:
            if (k in g_cfg_norm) != (k in c_cfg_norm):
                report.mismatches.append(f"build/tethys/index/config.json: key presence mismatch for {k!r}")
            else:
                report.normalized_fields.append(
                    f"build/tethys/index/config.json.{k}: {g_cfg_norm[k]!r} vs {c_cfg_norm[k]!r}"
                )
                g_cfg_norm[k] = "<NORMALIZED>"
                c_cfg_norm[k] = "<NORMALIZED>"
    if g_cfg_norm != c_cfg_norm:
        report.mismatches.append(f"build/tethys/index/config.json: mismatch ({g_cfg_norm} vs {c_cfg_norm})")

    # 2. gene_to_data.pkl.gz
    g_gene = _read_pickle_gz(golden_index / "database" / "gene_to_data.pkl.gz")
    c_gene = _read_pickle_gz(candidate_index / "database" / "gene_to_data.pkl.gz")
    if set(g_gene.keys()) != set(c_gene.keys()):
        report.mismatches.append("build/tethys/index/database/gene_to_data.pkl.gz: gene key sets differ")
    else:
        for gid in sorted(g_gene.keys()):
            gd = dict(g_gene[gid])
            cd = dict(c_gene[gid])
            if set(gd.get("features", ())) != set(cd.get("features", ())):
                report.mismatches.append(f"gene_to_data[{gid}]: feature sets differ")
            gd_rest = {k: v for k, v in gd.items() if k != "features"}
            cd_rest = {k: v for k, v in cd.items() if k != "features"}
            if gd_rest != cd_rest:
                report.mismatches.append(f"gene_to_data[{gid}]: metadata differs ({gd_rest} vs {cd_rest})")

    # 3. genome_to_data.pkl.gz (map only filepath to verified assembly identity)
    g_genome = _read_pickle_gz(golden_index / "database" / "genome_to_data.pkl.gz")
    c_genome = _read_pickle_gz(candidate_index / "database" / "genome_to_data.pkl.gz")
    golden_fp_to_id: dict[str, str] = {}
    candidate_fp_to_id: dict[str, str] = {}
    for gid, data in g_genome.items():
        if "filepath" in data:
            golden_fp_to_id[data["filepath"]] = gid
    for gid, data in c_genome.items():
        if "filepath" in data:
            candidate_fp_to_id[data["filepath"]] = gid

    if set(g_genome.keys()) != set(c_genome.keys()):
        report.mismatches.append("build/tethys/index/database/genome_to_data.pkl.gz: genome key sets differ")
    else:
        for gid in sorted(g_genome.keys()):
            gd = dict(g_genome[gid])
            cd = dict(c_genome[gid])
            if ("filepath" in gd) != ("filepath" in cd):
                report.mismatches.append(f"genome_to_data[{gid}]: filepath presence mismatch")
            elif "filepath" in gd:
                g_id = _resolve_locator(gd["filepath"], golden_assembly_map, report, f"genome_to_data[{gid}][golden]")
                c_id = _resolve_locator(cd["filepath"], candidate_assembly_map, report, f"genome_to_data[{gid}][candidate]")
                if g_id != c_id:
                    report.mismatches.append(f"genome_to_data[{gid}]: assembly identity mismatch ({g_id} vs {c_id})")
            gd_rest = {k: v for k, v in gd.items() if k != "filepath"}
            cd_rest = {k: v for k, v in cd.items() if k != "filepath"}
            if gd_rest != cd_rest:
                report.mismatches.append(f"genome_to_data[{gid}]: metadata differs ({gd_rest} vs {cd_rest})")

    # 4. pathway_to_data.pkl.gz exact hash check when present
    g_pw = golden_index / "database" / "pathway_to_data.pkl.gz"
    c_pw = candidate_index / "database" / "pathway_to_data.pkl.gz"
    if g_pw.is_file() != c_pw.is_file():
        report.mismatches.append(f"pathway_to_data.pkl.gz presence mismatch ({g_pw.is_file()} vs {c_pw.is_file()})")
    elif g_pw.is_file():
        gh = sha256_file(g_pw)
        ch = sha256_file(c_pw)
        if gh != ch:
            report.mismatches.append(f"pathway_to_data.pkl.gz SHA-256 mismatch ({gh} vs {ch})")
        if expected_pathway_db_sha256 and ch != expected_pathway_db_sha256:
            report.mismatches.append(
                f"pathway_to_data.pkl.gz SHA-256 {ch} != frozen DB hash {expected_pathway_db_sha256}"
            )

    # 5. Salmon index and Sylph sketch presence & non-empty check
    for side, idx_dir in (("golden", golden_index), ("candidate", candidate_index)):
        salmon_dir = idx_dir / "salmon_index"
        for fn in SALMON_INDEX_EXPECTED_FILES:
            p = salmon_dir / fn
            if not p.is_file() or p.stat().st_size == 0:
                report.mismatches.append(f"index[{side}]/salmon_index/{fn}: missing or empty")
        syldbs = list((idx_dir / "database").glob("*.syldb"))
        if not syldbs or any(s.stat().st_size == 0 for s in syldbs):
            report.mismatches.append(f"index[{side}]/database/*.syldb: missing or empty Sylph sketch")
    compare_md5_inventories(golden_index, candidate_index, report)

    return golden_fp_to_id, candidate_fp_to_id


def compare_checkm2_quality_report(
    golden: Path,
    candidate: Path,
    report: ComparisonReport,
    *,
    expected_genomes: set[str] | None = None,
) -> None:
    """Compare build/checkm2/quality_report.tsv per §6."""
    def _load(path: Path, side: str) -> tuple[list[str], dict[str, dict[str, str]]]:
        with path.open("r", encoding="utf-8", newline="") as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            header = list(reader.fieldnames or [])
            rows: dict[str, dict[str, str]] = {}
            for row in reader:
                name = row["Name"]
                if name in rows:
                    report.mismatches.append(f"quality_report.tsv[{side}]: duplicate genome ID {name!r}")
                rows[name] = row
        return header, rows

    g_hdr, g_rows = _load(golden, "golden")
    c_hdr, c_rows = _load(candidate, "candidate")
    if g_hdr != c_hdr:
        report.mismatches.append(f"quality_report.tsv: header mismatch ({g_hdr} vs {c_hdr})")
        return
    if set(g_rows.keys()) != set(c_rows.keys()):
        report.mismatches.append(
            f"quality_report.tsv: genome ID sets differ ({sorted(g_rows)} vs {sorted(c_rows)})"
        )
        return
    if expected_genomes is not None and set(g_rows.keys()) != expected_genomes:
        report.mismatches.append(
            f"quality_report.tsv: genome IDs {sorted(g_rows)} != expected {sorted(expected_genomes)}"
        )

    for gid in sorted(g_rows.keys()):
        for col in g_hdr:
            gv = g_rows[gid][col]
            cv = c_rows[gid][col]
            if col in CHECKM2_CONTINUOUS_COLUMNS:
                err = compare_continuous_value(float(gv), float(cv), f"quality_report[{gid}].{col}")
            else:
                err = compare_discrete_value(gv, cv, f"quality_report[{gid}].{col}")
            if err:
                report.mismatches.append(err)


def compare_sylph_profile_tsv_gz(
    golden: Path,
    candidate: Path,
    golden_fp_to_id: dict[str, str],
    candidate_fp_to_id: dict[str, str],
    report: ComparisonReport,
    label: str,
) -> None:
    """Compare sylph_profile.tsv.gz after verifying exact intra-run Genome_file -> id_genome keys (§6)."""
    def _load(path: Path, fp_to_id: dict[str, str], side: str) -> tuple[list[str], dict[str, dict[str, str]]]:
        with _open_text_maybe_gz(path) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            header = list(reader.fieldnames or [])
            rows: dict[str, dict[str, str]] = {}
            for row in reader:
                raw_gf = row["Genome_file"]
                if raw_gf not in fp_to_id:
                    report.mismatches.append(
                        f"{label}[{side}]: raw Sylph Genome_file {raw_gf!r} missing from intra-run genome_to_data"
                    )
                    continue
                gid = fp_to_id[raw_gf]
                if gid in rows:
                    report.mismatches.append(f"{label}[{side}]: duplicate genome row {gid!r}")
                report.normalized_fields.append(f"{label}[{side}].Genome_file: {raw_gf} -> {gid}")
                rows[gid] = row
        return header, rows

    g_hdr, g_rows = _load(golden, golden_fp_to_id, "golden")
    c_hdr, c_rows = _load(candidate, candidate_fp_to_id, "candidate")
    if g_hdr != c_hdr:
        report.mismatches.append(f"{label}: header mismatch ({g_hdr} vs {c_hdr})")
        return
    if set(g_rows.keys()) != set(c_rows.keys()):
        report.mismatches.append(f"{label}: detected genome keys differ ({sorted(g_rows)} vs {sorted(c_rows)})")
        return

    for gid in sorted(g_rows.keys()):
        for col in g_hdr:
            if col in {"Sample_file", "Genome_file"}:
                if col == "Sample_file" and g_rows[gid][col] != c_rows[gid][col]:
                    report.normalized_fields.append(
                        f"{label}[{gid}].Sample_file: {g_rows[gid][col]!r} vs {c_rows[gid][col]!r}"
                    )
                continue
            gv = g_rows[gid][col]
            cv = c_rows[gid][col]
            if col in SYLPH_CONTINUOUS_COLUMNS:
                if gv == "NA" or cv == "NA":
                    err = compare_discrete_value(gv, cv, f"{label}[{gid}].{col}")
                else:
                    err = compare_continuous_value(float(gv), float(cv), f"{label}[{gid}].{col}")
                if err:
                    report.mismatches.append(err)
            elif col in SYLPH_INTERVAL_COLUMNS:
                if gv == "NA" or cv == "NA":
                    err = compare_discrete_value(gv, cv, f"{label}[{gid}].{col}")
                    if err:
                        report.mismatches.append(err)
                else:
                    g_parts = gv.split("-")
                    c_parts = cv.split("-")
                    if len(g_parts) != len(c_parts):
                        report.mismatches.append(f"{label}[{gid}].{col}: interval shape mismatch ({gv!r} vs {cv!r})")
                    else:
                        for i, (gp, cp) in enumerate(zip(g_parts, c_parts)):
                            err = compare_continuous_value(float(gp), float(cp), f"{label}[{gid}].{col}[{i}]")
                            if err:
                                report.mismatches.append(err)
            else:
                err = compare_discrete_value(gv, cv, f"{label}[{gid}].{col}")
                if err:
                    report.mismatches.append(err)


def compare_salmon_estimates(golden, candidate, metric: str, report: ComparisonReport, label: str) -> None:
    """Compare one aligned functional metric for one sample, with the §6 repeatability bounds."""
    import numpy as np
    import pandas as pd

    g, c = (np.asarray(v, dtype=float).ravel() for v in (golden, candidate))
    finite = np.isfinite(g)
    if not np.array_equal(finite, np.isfinite(c)) or not np.array_equal(g[~finite], c[~finite], equal_nan=True):
        report.mismatches.append(f"{label}: nonfinite estimates differ")
        return
    g, c = g[finite], c[finite]
    if not len(g):
        return
    atol, rtol = SALMON_TOLERANCES[metric]
    tolerance = atol + rtol * np.abs(g)
    if metric == "number_of_reads":
        mass_delta = abs(c.sum() - g.sum())
        if mass_delta > SALMON_READ_MASS_ATOL:
            report.mismatches.append(
                f"{label}: read mass differs by {mass_delta:.8g} (limit {SALMON_READ_MASS_ATOL})"
            )
    outside = np.flatnonzero(np.abs(c - g) > tolerance)
    if outside.size:
        i = outside[0]
        report.mismatches.append(f"{label}: {outside.size} estimates outside tolerance; first finite cell "
                                 f"{i}: golden={g[i]}, candidate={c[i]}, tolerance={tolerance[i]}")
    # Average ranks preserve ties. A formerly constant vector has no defined correlation.
    gr, cr = pd.Series(g).rank(), pd.Series(c).rank()
    if gr.nunique() == 1 or cr.nunique() == 1:
        if gr.nunique() != cr.nunique():
            report.mismatches.append(f"{label}: constant rank structure changed")
    else:
        rho = gr.corr(cr)
        if not rho >= SALMON_MIN_SPEARMAN:
            report.mismatches.append(f"{label}: Spearman correlation {rho:.9f} below {SALMON_MIN_SPEARMAN}")


def compare_parquet_tables(
    golden: Path,
    candidate: Path,
    report: ComparisonReport,
    label: str,
    *,
    discrete: bool = False,
    functional: bool = False,
) -> None:
    """Compare labeled Parquet DataFrames by exact index/columns/dtypes and numeric rules (§6)."""
    import pandas as pd

    gdf = pd.read_parquet(golden)
    cdf = pd.read_parquet(candidate)

    if gdf.shape != cdf.shape:
        report.mismatches.append(f"{label}: shape mismatch ({gdf.shape} vs {cdf.shape})")
        return
    if gdf.index.has_duplicates or cdf.index.has_duplicates:
        report.mismatches.append(f"{label}: duplicate index keys detected")
        return
    if gdf.columns.has_duplicates or cdf.columns.has_duplicates:
        report.mismatches.append(f"{label}: duplicate column names detected")
        return
    if set(gdf.columns) != set(cdf.columns):
        report.mismatches.append(f"{label}: columns differ ({list(gdf.columns)} vs {list(cdf.columns)})")
        return
    if gdf.index.names != cdf.index.names or set(gdf.index) != set(cdf.index):
        report.mismatches.append(f"{label}: index keys differ")
        return

    cols = list(gdf.columns)
    gdf_aligned = gdf.loc[gdf.index, cols]
    cdf_aligned = cdf.loc[gdf.index, cols]

    for col in cols:
        if gdf_aligned[col].dtype.kind != cdf_aligned[col].dtype.kind:
            report.mismatches.append(
                f"{label}[{col}]: logical dtype mismatch ({gdf_aligned[col].dtype} vs {cdf_aligned[col].dtype})"
            )
            continue
        if functional and not discrete and col in {"number_of_reads", "tpm"} and gdf[col].dtype.kind == "f":
            compare_salmon_estimates(gdf_aligned[col], cdf_aligned[col], col, report, f"{label}[{col}]")
            continue
        for idx_key, gv, cv in zip(gdf_aligned.index, gdf_aligned[col].tolist(), cdf_aligned[col].tolist()):
            if discrete or gdf_aligned[col].dtype.kind != "f":
                err = compare_discrete_value(gv, cv, f"{label}[{idx_key}, {col}]")
            else:
                err = compare_continuous_value(float(gv), float(cv), f"{label}[{idx_key}, {col}]")
            if err:
                report.mismatches.append(err)
                return


def compare_netcdf_files(
    golden: Path,
    candidate: Path,
    report: ComparisonReport,
    label: str,
    *,
    expected_samples: tuple[str, ...] | None = None,
) -> None:
    """Compare merged xarray/h5netcdf datasets by labeled coordinates and rules (§6)."""
    import xarray as xr

    with xr.open_dataset(golden, engine="h5netcdf") as gds, xr.open_dataset(candidate, engine="h5netcdf") as cds:
        if set(gds.data_vars) != set(cds.data_vars):
            report.mismatches.append(
                f"{label}: data_vars differ ({sorted(gds.data_vars)} vs {sorted(cds.data_vars)})"
            )
            return
        if set(gds.dims) != set(cds.dims):
            report.mismatches.append(f"{label}: dims differ ({dict(gds.dims)} vs {dict(cds.dims)})")
            return
        for dim in sorted(gds.dims):
            if gds.sizes[dim] != cds.sizes[dim]:
                report.mismatches.append(f"{label}: dim {dim!r} size differs ({gds.sizes[dim]} vs {cds.sizes[dim]})")
                return
            g_coord = gds.coords[dim].values.tolist()
            c_coord = cds.coords[dim].values.tolist()
            if len(g_coord) != len(set(g_coord)) or len(c_coord) != len(set(c_coord)):
                report.mismatches.append(f"{label}: duplicate coordinates on dim {dim!r}")
                return
            if Counter(g_coord) != Counter(c_coord):
                report.mismatches.append(f"{label}: coordinate multiset differs on dim {dim!r}")
                return
        if expected_samples is not None and "samples" in gds.coords:
            actual_samples = set(gds.coords["samples"].values.tolist())
            if actual_samples != set(expected_samples):
                report.mismatches.append(
                    f"{label}: samples {sorted(actual_samples)} != expected {sorted(expected_samples)}"
                )

        # Align candidate onto golden's exact labeled coordinate order
        sel_indexers = {dim: gds.coords[dim].values for dim in gds.dims}
        cds_aligned = cds.sel(sel_indexers)

        for var in sorted(gds.data_vars):
            g_da = gds[var]
            c_da = cds_aligned[var]
            if g_da.dims != c_da.dims:
                c_da = c_da.transpose(*g_da.dims)
            if g_da.dtype.kind != c_da.dtype.kind:
                report.mismatches.append(f"{label}[{var}]: logical dtype mismatch ({g_da.dtype} vs {c_da.dtype})")
                continue
            is_discrete = var in DISCRETE_NC_VARS or g_da.dtype.kind not in {"f"}
            if (Path(label).name.startswith(("feature.", "pathway.")) and not is_discrete
                    and var in {"number_of_reads", "tpm"}):
                for sample in g_da.coords["samples"].values:
                    compare_salmon_estimates(g_da.sel(samples=sample), c_da.sel(samples=sample),
                                             var, report, f"{label}[{sample}][{var}]")
                continue
            g_flat = g_da.values.ravel().tolist()
            c_flat = c_da.values.ravel().tolist()
            for pos, (gv, cv) in enumerate(zip(g_flat, c_flat)):
                if is_discrete:
                    err = compare_discrete_value(gv, cv, f"{label}[{var}][{pos}]")
                else:
                    err = compare_continuous_value(float(gv), float(cv), f"{label}[{var}][{pos}]")
                if err:
                    report.mismatches.append(err)
                    return


def _collect_relative_files(root: Path) -> set[str]:
    files: set[str] = set()
    for dirpath, _dirnames, filenames in os.walk(root):
        for fn in filenames:
            p = Path(dirpath) / fn
            files.add(p.relative_to(root).as_posix())
    return files


def compare_run_outputs(
    golden_root: Path,
    candidate_root: Path,
    *,
    golden_assembly_map: dict[str, str],
    candidate_assembly_map: dict[str, str],
    golden_cds_map: dict[str, str] | None = None,
    candidate_cds_map: dict[str, str] | None = None,
    skip_checkm2: bool = True,
    expected_samples: tuple[str, ...] = ("mock A", "mock-B", "mock.C"),
    expected_pathway_db_sha256: str | None = None,
) -> ComparisonReport:
    """Full Layer 2 functional-equivalence comparator across golden vs candidate results roots (§6)."""
    report = ComparisonReport()
    golden_root = Path(golden_root)
    candidate_root = Path(candidate_root)

    if _collect_relative_files(golden_root) != _collect_relative_files(candidate_root):
        report.mismatches.append("Published file inventories differ")

    # 1. CheckM2 conditional presence
    if skip_checkm2:
        for side, root in (("golden", golden_root), ("candidate", candidate_root)):
            if (root / "build" / "checkm2").exists():
                report.mismatches.append(f"{side}: build/checkm2 must not exist when skip_checkm2=True")
    else:
        compare_checkm2_quality_report(
            golden_root / "build" / "checkm2" / "quality_report.tsv",
            candidate_root / "build" / "checkm2" / "quality_report.tsv",
            report,
        )

    # 2. Clusters
    for name in ("genome_clusters.tsv", "representatives.tsv"):
        gp = golden_root / "build" / "clusters" / name
        cp = candidate_root / "build" / "clusters" / name
        if gp.is_file() or cp.is_file():
            if not (gp.is_file() and cp.is_file()):
                report.mismatches.append(f"build/clusters/{name}: presence mismatch")
            else:
                compare_cluster_tables(gp, cp, golden_assembly_map, candidate_assembly_map, report, f"build/clusters/{name}")
                report.checked_files.append(f"build/clusters/{name}")

    # 3. Prodigal
    g_prod = golden_root / "build" / "prodigal"
    c_prod = candidate_root / "build" / "prodigal"
    if g_prod.is_dir() or c_prod.is_dir():
        g_names = {p.name for p in g_prod.iterdir() if p.is_file()} if g_prod.is_dir() else set()
        c_names = {p.name for p in c_prod.iterdir() if p.is_file()} if c_prod.is_dir() else set()
        if g_names != c_names:
            report.mismatches.append(f"build/prodigal: filename sets differ ({sorted(g_names)} vs {sorted(c_names)})")
        else:
            for fn in sorted(g_names):
                if fn.endswith((".faa", ".ffn")):
                    compare_fasta_files(g_prod / fn, c_prod / fn, report, f"build/prodigal/{fn}")
                elif fn.endswith(".gff"):
                    compare_gff_files(g_prod / fn, c_prod / fn, report, f"build/prodigal/{fn}")
                report.checked_files.append(f"build/prodigal/{fn}")

    # 4. KOfam + concatenated annotations
    g_kofam = golden_root / "build" / "kofam"
    c_kofam = candidate_root / "build" / "kofam"
    if g_kofam.is_dir() or c_kofam.is_dir():
        g_names = {p.name for p in g_kofam.glob("*.kofam.tsv")} if g_kofam.is_dir() else set()
        c_names = {p.name for p in c_kofam.glob("*.kofam.tsv")} if c_kofam.is_dir() else set()
        if g_names != c_names:
            report.mismatches.append(f"build/kofam: filename sets differ ({sorted(g_names)} vs {sorted(c_names)})")
        else:
            for fn in sorted(g_names):
                compare_kofam_tsv(g_kofam / fn, c_kofam / fn, report, f"build/kofam/{fn}")
                report.checked_files.append(f"build/kofam/{fn}")

    g_ann = golden_root / "build" / "tethys" / "annotations.tsv.gz"
    c_ann = candidate_root / "build" / "tethys" / "annotations.tsv.gz"
    if g_ann.is_file() or c_ann.is_file():
        if not (g_ann.is_file() and c_ann.is_file()):
            report.mismatches.append("build/tethys/annotations.tsv.gz: presence mismatch")
        else:
            compare_annotations_tsv_gz(g_ann, c_ann, report, "build/tethys/annotations.tsv.gz")
            report.checked_files.append("build/tethys/annotations.tsv.gz")

    # 5. Manifest & preprocess
    g_man = golden_root / "build" / "tethys" / "manifest.tsv"
    c_man = candidate_root / "build" / "tethys" / "manifest.tsv"
    if (g_man.is_file() or c_man.is_file()) and golden_cds_map is not None and candidate_cds_map is not None:
        if not (g_man.is_file() and c_man.is_file()):
            report.mismatches.append("build/tethys/manifest.tsv: presence mismatch")
        else:
            compare_manifest_tsv(
                g_man, c_man, golden_assembly_map, candidate_assembly_map, golden_cds_map, candidate_cds_map, report
            )
            report.checked_files.append("build/tethys/manifest.tsv")

    g_pre = golden_root / "build" / "tethys" / "preprocess"
    c_pre = candidate_root / "build" / "tethys" / "preprocess"
    if g_pre.is_dir() or c_pre.is_dir():
        if not (g_pre.is_dir() and c_pre.is_dir()):
            report.mismatches.append("build/tethys/preprocess: presence mismatch")
        else:
            compare_preprocess_directory(g_pre, c_pre, golden_assembly_map, candidate_assembly_map, report)
            report.checked_files.append("build/tethys/preprocess")

    # 6. Index
    g_idx = golden_root / "build" / "tethys" / "index"
    c_idx = candidate_root / "build" / "tethys" / "index"
    golden_fp_to_id: dict[str, str] = {}
    candidate_fp_to_id: dict[str, str] = {}
    if g_idx.is_dir() or c_idx.is_dir():
        if not (g_idx.is_dir() and c_idx.is_dir()):
            report.mismatches.append("build/tethys/index: presence mismatch")
        else:
            golden_fp_to_id, candidate_fp_to_id = compare_index_directory(
                g_idx,
                c_idx,
                golden_assembly_map,
                candidate_assembly_map,
                report,
                expected_pathway_db_sha256=expected_pathway_db_sha256,
            )
            report.checked_files.append("build/tethys/index")

    compare_profile_outputs(golden_root, candidate_root, golden_fp_to_id, candidate_fp_to_id,
                            expected_samples, report)
    return report


def compare_profile_only_outputs(
    golden_root: Path,
    candidate_root: Path,
    expected_samples: tuple[str, ...] = ("mock A", "mock-B", "mock.C"),
) -> ComparisonReport:
    """Compare a profile-only run that used the full golden run's index."""
    report = ComparisonReport()
    expected = {p for p in _collect_relative_files(golden_root) if p.startswith(("profile/", "artifacts/"))}
    if not expected or expected != _collect_relative_files(candidate_root):
        report.mismatches.append("Profile-only published file inventories differ")
    genome_data = _read_pickle_gz(golden_root / "build/tethys/index/database/genome_to_data.pkl.gz")
    fp_to_id = {data["filepath"]: genome for genome, data in genome_data.items()}
    if len(fp_to_id) != len(genome_data):
        report.mismatches.append("Shared golden index has duplicate genome locators")
    compare_profile_outputs(golden_root, candidate_root, fp_to_id, fp_to_id, expected_samples, report)
    return report


def compare_profile_outputs(
    golden_root: Path,
    candidate_root: Path,
    golden_fp_to_id: dict[str, str],
    candidate_fp_to_id: dict[str, str],
    expected_samples: tuple[str, ...],
    report: ComparisonReport,
) -> None:
    # Profile taxonomy and functional outputs
    for branch in ("tax", "func"):
        g_b = golden_root / "profile" / branch
        c_b = candidate_root / "profile" / branch
        if not (g_b.is_dir() or c_b.is_dir()):
            continue
        g_samples = {p.name for p in g_b.iterdir() if p.is_dir()} if g_b.is_dir() else set()
        c_samples = {p.name for p in c_b.iterdir() if p.is_dir()} if c_b.is_dir() else set()
        if g_samples != c_samples:
            report.mismatches.append(f"profile/{branch}: sample dirs differ ({sorted(g_samples)} vs {sorted(c_samples)})")
            continue
        if expected_samples and g_samples != set(expected_samples):
            report.mismatches.append(
                f"profile/{branch}: sample dirs {sorted(g_samples)} != expected {sorted(expected_samples)}"
            )
        for sample in sorted(g_samples):
            g_out = g_b / sample / "output"
            c_out = c_b / sample / "output"
            g_files = {p.name for p in g_out.iterdir() if p.is_file()} if g_out.is_dir() else set()
            c_files = {p.name for p in c_out.iterdir() if p.is_file()} if c_out.is_dir() else set()
            if g_files != c_files:
                report.mismatches.append(
                    f"profile/{branch}/{sample}/output: file sets differ ({sorted(g_files)} vs {sorted(c_files)})"
                )
                continue
            for fn in sorted(g_files):
                rel = f"profile/{branch}/{sample}/output/{fn}"
                if fn == "sylph_profile.tsv.gz":
                    compare_sylph_profile_tsv_gz(
                        g_out / fn, c_out / fn, golden_fp_to_id, candidate_fp_to_id, report, rel
                    )
                elif fn.endswith(".parquet"):
                    if not all(find_spec(dep) for dep in TABULAR_DEPS):
                        report.mismatches.append(f"{rel}: pandas/pyarrow required to compare Parquet files")
                    else:
                        is_discrete = fn.startswith(DISCRETE_PARQUET_PREFIXES)
                        compare_parquet_tables(g_out / fn, c_out / fn, report, rel, discrete=is_discrete,
                                               functional=branch == "func" and "_abundances." in fn)
                report.checked_files.append(rel)

    # Merged artifacts/*.nc
    g_art = golden_root / "artifacts"
    c_art = candidate_root / "artifacts"
    if g_art.is_dir() or c_art.is_dir():
        g_ncs = {p.name for p in g_art.glob("*.nc")} if g_art.is_dir() else set()
        c_ncs = {p.name for p in c_art.glob("*.nc")} if c_art.is_dir() else set()
        if g_ncs != c_ncs:
            report.mismatches.append(f"artifacts: NetCDF file sets differ ({sorted(g_ncs)} vs {sorted(c_ncs)})")
        else:
            for fn in sorted(g_ncs):
                rel = f"artifacts/{fn}"
                if not all(find_spec(dep) for dep in NETCDF_DEPS):
                    report.mismatches.append(f"{rel}: xarray/h5netcdf required to compare NetCDF files")
                else:
                    compare_netcdf_files(g_art / fn, c_art / fn, report, rel, expected_samples=expected_samples)
                report.checked_files.append(rel)



# ---------------------------------------------------------------------------
# Offline Unit Tests (always run locally with zero AWS credentials)
# ---------------------------------------------------------------------------


def _write_deterministic_gz(path: Path, content: bytes) -> None:
    with path.open("wb") as raw_fh:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw_fh, mtime=0) as gz_fh:
            gz_fh.write(content)


def _materialize_synthetic_frozen_fixture(root: Path, n_pairs: int = 4) -> Path:
    (root / "genomes" / "nested").mkdir(parents=True)
    (root / "reads").mkdir(parents=True)
    (root / "genomes" / "GCF_020181455.1.fna").write_text(">contig1\nACGTACGTACGT\n", encoding="utf-8")
    (root / "genomes" / "nested" / "GCF_020353915.1.fna").write_text(">contig2\nTGCATGCATGCA\n", encoding="utf-8")

    sheet_lines = ["sample_id,fastq_1,fastq_2"]
    for idx, (sid, run_acc, r1_rel, r2_rel) in enumerate(FROZEN_SAMPLES):
        sheet_lines.append(f"{sid},{r1_rel},{r2_rel}")
        r1_buf: list[str] = []
        r2_buf: list[str] = []
        base = "ACGT"[idx]
        for pair_i in range(n_pairs):
            rid = f"{run_acc}.{pair_i + 1}"
            r1_buf.append(f"@{rid}/1 length=8\n{base * 4}ACGT\n+\nIIIIIIII\n")
            r2_buf.append(f"@{rid}/2 length=8\nTGCA{base * 4}\n+\nIIIIIIII\n")
        _write_deterministic_gz(root / r1_rel, "".join(r1_buf).encode("ascii"))
        _write_deterministic_gz(root / r2_rel, "".join(r2_buf).encode("ascii"))
    (root / "samplesheet.csv").write_text("\n".join(sheet_lines) + "\n", encoding="utf-8")
    return root


class FixtureValidatorTests(unittest.TestCase):
    def test_checked_in_mini_fixture_bytes_remain_preserved(self):
        mini = REPO / "examples" / "mini"
        fasta_lines = (mini / "genomes" / "sampleA.fna").read_text().strip().splitlines()
        self.assertEqual(len(fasta_lines), 2)
        self.assertEqual(len(fasta_lines[1]), 12)
        with (mini / "samplesheet.csv").open(newline="") as fh:
            sheet_rows = list(csv.reader(fh))
        self.assertEqual(sheet_rows[0], ["sample_id", "fastq_1", "fastq_2"])
        self.assertEqual(len(sheet_rows), 2)
        self.assertEqual(sheet_rows[1][0], "sampleA")

    def test_frozen_fixture_validator_accepts_valid_layout_and_roundtrips_manifest(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fixture = _materialize_synthetic_frozen_fixture(Path(tmpdir), n_pairs=4)
            manifest = validate_frozen_fixture_directory(fixture, expected_pairs=4)
            self.assertEqual(manifest["bioproject"], FROZEN_BIOPROJECT)
            self.assertEqual(list(manifest["samples"].keys()), ["mock A", "mock-B", "mock.C"])
            self.assertEqual(set(manifest["assemblies"].keys()), {"GCF_020181455.1", "GCF_020353915.1"})
            # Round-trip lock verification passes
            validate_frozen_fixture_directory(fixture, expected_pairs=4, expected_manifest=manifest)

    def test_frozen_fixture_validator_rejects_mate_mismatch_and_insufficient_pairs(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fixture = _materialize_synthetic_frozen_fixture(Path(tmpdir), n_pairs=4)
            with self.assertRaisesRegex(ValueError, "Expected exactly 5 read pairs"):
                validate_frozen_fixture_directory(fixture, expected_pairs=5)

            # Corrupt mate ID in mock A R2
            r2 = fixture / "reads" / "SRR17380241_R2.fastq.gz"
            bad_r2 = "@WRONG.1/2\nTGCAACGT\n+\nIIIIIIII\n" * 4
            _write_deterministic_gz(r2, bad_r2.encode("ascii"))
            with self.assertRaisesRegex(ValueError, "Mate ID mismatch"):
                validate_frozen_fixture_directory(fixture, expected_pairs=4)

    def test_frozen_fixture_validator_rejects_nondeterministic_gzip_and_bad_sheet_order(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            fixture = _materialize_synthetic_frozen_fixture(Path(tmpdir), n_pairs=2)
            # Rewrite R1 with non-zero mtime + FNAME
            r1 = fixture / "reads" / "SRR17380241_R1.fastq.gz"
            raw = gzip.decompress(r1.read_bytes())
            with r1.open("wb") as fh:
                with gzip.GzipFile(filename="SRR17380241_R1.fastq", mode="wb", fileobj=fh, mtime=1700000000) as gz:
                    gz.write(raw)
            with self.assertRaisesRegex(ValueError, "FNAME"):
                validate_frozen_fixture_directory(fixture, expected_pairs=2)

        with tempfile.TemporaryDirectory() as tmpdir:
            fixture = _materialize_synthetic_frozen_fixture(Path(tmpdir), n_pairs=2)
            lines = (fixture / "samplesheet.csv").read_text().splitlines()
            # Swap sample order
            (fixture / "samplesheet.csv").write_text("\n".join([lines[0], lines[2], lines[1], lines[3]]) + "\n")
            with self.assertRaisesRegex(ValueError, "frozen table order"):
                validate_frozen_fixture_directory(fixture, expected_pairs=2)

    def test_frozen_reference_lock_rejects_kofam_stub_marker(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            kofam = tmp / "kofam"
            kofam.mkdir()
            (kofam / ".stub").write_text("")
            (kofam / "ko_list").write_text("knum\tthreshold\n")
            with self.assertRaisesRegex(ValueError, r"\.stub"):
                validate_frozen_reference_lock(kofam_dir=kofam)

            # Valid frozen reference set passes
            (kofam / ".stub").unlink()
            (kofam / "profiles.tar.gz").write_bytes(b"\x1f\x8b\x08\x00dummy")
            dmnd = tmp / "uniref100.KO.1.dmnd"
            dmnd.write_bytes(b"DIAMOND")
            pathway = tmp / "pathway.pkl.gz"
            pathway.write_bytes(b"\x1f\x8b\x08\x00pathway")
            lock = validate_frozen_reference_lock(kofam_dir=kofam, checkm2_dmnd=dmnd, pathway_db=pathway)
            self.assertIn("kofam", lock)
            self.assertIn("checkm2", lock)
            self.assertIn("pathway_db", lock)


class Layer1PolicyAndTraceTests(unittest.TestCase):
    def test_queue_resource_envelope_accepts_spec_contract_and_rejects_oversized_process(self):
        spec_resources = {proc: (cpus, mem) for proc, (_img, cpus, mem, _hrs) in AWS_PROCESS_CONTRACT.items()}
        self.assertEqual(
            validate_queue_resource_envelope(
                spec_resources, max_vcpus=8, registered_cpu_units=8192, registered_memory_mib=30800
            ),
            [],
        )
        # 16 GiB nominal worker (~15,600 MiB registered) cannot schedule TETHYS_INDEX (16,384 MiB)
        errs_16g = validate_queue_resource_envelope(
            spec_resources, max_vcpus=8, registered_cpu_units=8192, registered_memory_mib=15600
        )
        self.assertTrue(any("TETHYS_INDEX" in e and "16384" in e for e in errs_16g), errs_16g)

        # Oversized vCPU request must name the process and requested capacity
        bad = dict(spec_resources)
        bad["PROFILE_FUNC"] = (16, 12288)
        errs_cpu = validate_queue_resource_envelope(bad, max_vcpus=8, registered_cpu_units=8192, registered_memory_mib=30800)
        self.assertTrue(any("PROFILE_FUNC" in e and "16 vCPU" in e for e in errs_cpu), errs_cpu)

    def test_disk_admission_formula_enforces_25_percent_free_reserve(self):
        # 10 AMI + 25 images + 5 logs + 100 scratch = 140 / 0.75 = 186.67 -> 187 GiB <= 200 GiB
        req = compute_required_root_volume_gib(10.0, 25.0, 5.0, 100.0)
        self.assertEqual(req, 187)
        self.assertLessEqual(req, DEFAULT_VALIDATION_ROOT_GIB)
        # Exceeds 200 GiB if concurrent scratch pushes total > 150 GiB
        req_large = compute_required_root_volume_gib(10.0, 25.0, 5.0, 120.0)
        self.assertEqual(req_large, 214)
        self.assertGreater(req_large, DEFAULT_VALIDATION_ROOT_GIB)

    def test_bounded_spot_retry_policy_retries_only_host_ec2_up_to_bound(self):
        # Qualifying Spot reclamation on attempt 1 of 2 -> RETRY
        self.assertEqual(
            evaluate_aws_batch_retry_policy(
                max_spot_attempts=2,
                process_error_strategy="terminate",
                process_max_retries=0,
                attempt_number=1,
                status_reason="Host EC2 (instance i-0123456789abcdef0) terminated.",
                exit_code=None,
                attempt_duration_seconds=3600,
            ),
            "RETRY",
        )
        # Attempt 2 of 2 -> terminal EXIT (bound respected)
        self.assertEqual(
            evaluate_aws_batch_retry_policy(
                max_spot_attempts=2,
                process_error_strategy="terminate",
                process_max_retries=0,
                attempt_number=2,
                status_reason="Host EC2 (instance i-0123456789abcdef1) terminated.",
                exit_code=None,
                attempt_duration_seconds=3600,
            ),
            "EXIT",
        )
        # Non-qualifying container failures (OOM 137, SIGTERM 143, tool error 1) -> immediate EXIT
        for reason, code in (
            ("Essential container in task exited", 1),
            ("OutOfMemoryError: Container killed due to memory usage", 137),
            ("Job attempt duration exceeded", 143),
        ):
            self.assertEqual(
                evaluate_aws_batch_retry_policy(
                    max_spot_attempts=2,
                    process_error_strategy="terminate",
                    process_max_retries=0,
                    attempt_number=1,
                    status_reason=reason,
                    exit_code=code,
                    attempt_duration_seconds=3600,
                ),
                "EXIT",
            )
        # Disallow module-level retry (e.g. CHECKM2 un-overridden retry)
        with self.assertRaises(ValueError):
            evaluate_aws_batch_retry_policy(
                max_spot_attempts=2,
                process_error_strategy="retry",
                process_max_retries=2,
                attempt_number=1,
                status_reason="Essential container in task exited",
                exit_code=1,
                attempt_duration_seconds=3600,
            )

    def test_expected_logical_task_counts_match_spec_matrix(self):
        self.assertEqual(sum(expected_logical_task_counts("all", n_genomes=2, n_samples=3, skip_checkm2=True).values()), 17)
        self.assertEqual(sum(expected_logical_task_counts("all", n_genomes=2, n_samples=3, skip_checkm2=False).values()), 19)
        self.assertEqual(sum(expected_logical_task_counts("build", n_genomes=2, n_samples=3, skip_checkm2=True).values()), 10)
        self.assertEqual(sum(expected_logical_task_counts("build", n_genomes=2, n_samples=3, skip_checkm2=False).values()), 12)
        self.assertEqual(sum(expected_logical_task_counts("profile", n_genomes=2, n_samples=3).values()), 7)
        self.assertEqual(sum(expected_logical_task_counts("merge").values()), 1)

    def test_trace_validator_detects_channel_exhaustion_deduplicates_retries_and_checks_resume(self):
        def _trace_from_rows(rows: list[tuple[str, str]]) -> str:
            lines = ["task_id\thash\tnative_id\tname\tstatus\texit"]
            for i, (name, status) in enumerate(rows, start=1):
                lines.append(f"{i}\taa/bb{i}\tjob-{i}\t{name}\t{status}\t0")
            return "\n".join(lines) + "\n"

        profile_rows = [
            ("profile_phase:PROFILE_TAX (mock A)", "FAILED"),  # retried once
            ("profile_phase:PROFILE_TAX (mock A)", "COMPLETED"),
            ("profile_phase:PROFILE_TAX (mock-B)", "COMPLETED"),
            ("profile_phase:PROFILE_TAX (mock.C)", "COMPLETED"),
            ("profile_phase:PROFILE_FUNC (mock A)", "COMPLETED"),
            ("profile_phase:PROFILE_FUNC (mock-B)", "COMPLETED"),
            ("profile_phase:PROFILE_FUNC (mock.C)", "COMPLETED"),
            ("merge_phase:MERGE_ARTIFACTS", "COMPLETED"),
        ]
        recs = parse_nextflow_trace(_trace_from_rows(profile_rows))
        self.assertEqual(validate_trace_logical_tasks(recs, mode="profile"), [])

        # Channel exhaustion (dropping mock.C) must fail
        dropped = [r for r in profile_rows if "mock.C" not in r[0]]
        errs = validate_trace_logical_tasks(parse_nextflow_trace(_trace_from_rows(dropped)), mode="profile")
        self.assertTrue(any("channel exhaustion" in e or "mismatch" in e for e in errs), errs)

        # Standalone merge under -resume must be COMPLETED, never CACHED
        merge_cached = parse_nextflow_trace(_trace_from_rows([("merge_phase:MERGE_ARTIFACTS", "CACHED")]))
        errs_merge = validate_trace_logical_tasks(merge_cached, mode="merge", expect_all_cached=True)
        self.assertTrue(any("must not be cached" in e for e in errs_merge), errs_merge)

        merge_fresh = parse_nextflow_trace(_trace_from_rows([("merge_phase:MERGE_ARTIFACTS", "COMPLETED")]))
        self.assertEqual(validate_trace_logical_tasks(merge_fresh, mode="merge", expect_all_cached=True), [])

    def test_static_scan_tags_count_distinct_completions_and_deduplicate_only_retries(self):
        def scan(task, status, attempt):
            return TraceRecord("KOFAM_SCAN", "kofam", "KOFAM_SCAN (kofam)", status, "0", str(task),
                               attempt=attempt)
        others = [TraceRecord(name, "", name, "COMPLETED", "0") for name, count in
                  expected_logical_task_counts("build", n_genomes=2, n_samples=0).items()
                  if name != "KOFAM_SCAN" for _ in range(count)]
        scans = [scan(1, "FAILED", 1), scan(2, "COMPLETED", 1), scan(3, "COMPLETED", 2)]
        self.assertEqual(validate_trace_logical_tasks(others + scans, mode="build"), [])
        self.assertTrue(validate_trace_logical_tasks(others + scans[:2], mode="build"))
        self.assertTrue(validate_trace_logical_tasks(others + scans + [scan(4, "COMPLETED", 1)], mode="build"))

    def test_flat_config_parser_handles_multiline_before_script_and_regex_selectors(self):
        sample = (
            "process.executor = 'awsbatch'\n"
            "process.errorStrategy = 'terminate'\n"
            "process.maxRetries = 0\n"
            "process.'withName:CLUSTER_SKANI|PRODIGAL_PYRO'.beforeScript = 'export FOO=1\n"
            "python() { command python \"$@\"; }\n"
            "export -f python'\n"
            "process.'withName:CHECKM2'.memory = '16 GB'\n"
            "process.'withName:CHECKM2'.time = '6h'\n"
        )
        parsed = parse_nextflow_flat_config(sample)
        resolved_skani = resolve_process_directives(parsed, "CLUSTER_SKANI")
        self.assertEqual(resolved_skani["executor"], "awsbatch")
        self.assertIn("export -f python", resolved_skani["beforeScript"])
        resolved_checkm2 = resolve_process_directives(parsed, "CHECKM2")
        self.assertEqual(parse_memory_mib(resolved_checkm2["memory"]), 16384)
        self.assertEqual(parse_duration_seconds(resolved_checkm2["time"]), 6 * 3600)


class Layer2ComparatorTests(unittest.TestCase):
    def test_continuous_and_discrete_rules_enforce_spec_tolerances(self):
        # Continuous: abs(c - g) <= 1e-5 + 1e-4 * abs(g)
        self.assertIsNone(compare_continuous_value(100.0, 100.01, "ok"))
        self.assertIsNotNone(compare_continuous_value(100.0, 100.0101, "exceed"))
        self.assertIsNone(compare_continuous_value(0.0, 1e-5, "zero_edge"))
        self.assertIsNotNone(compare_continuous_value(0.0, 1.1e-5, "zero_exceed"))
        # NaN and signed Inf rules
        self.assertIsNone(compare_continuous_value(float("nan"), float("nan"), "nan"))
        self.assertIsNotNone(compare_continuous_value(float("nan"), 0.0, "nan_vs_0"))
        self.assertIsNone(compare_continuous_value(float("inf"), float("inf"), "+inf"))
        self.assertIsNotNone(compare_continuous_value(float("inf"), float("-inf"), "sign_inf"))
        # Discrete: exact equality even as floats, never rounded
        self.assertIsNone(compare_discrete_value(5.0, 5, "exact_float_int"))
        self.assertIsNotNone(compare_discrete_value(5.0, 5.000001, "no_rounding"))
        self.assertIsNotNone(compare_discrete_value(2**53, 2**53 + 1, "distinct_int64_counts"))

    def test_sylph_true_cov_is_continuous_but_containment_is_exact(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            golden = Path(tmpdir) / "golden.tsv.gz"
            candidate = Path(tmpdir) / "candidate.tsv.gz"
            locators = {"genome.fna": "g1"}

            def write_profile(path, coverage, containment):
                with gzip.open(path, "wt") as fh:
                    fh.write("Sample_file\tGenome_file\tTrue_cov\tContainment_ind\n")
                    fh.write(f"reads\tgenome.fna\t{coverage}\t{containment}\n")

            write_profile(golden, "2.187", "12067/15435")
            for coverage, containment, mismatch in (
                ("2.1871", "12067/15435", None),
                ("2.188", "12067/15435", "True_cov"),
                ("NA", "12067/15435", "True_cov"),
                ("2.187", "12068/15435", "Containment_ind"),
            ):
                with self.subTest(coverage=coverage, containment=containment):
                    write_profile(candidate, coverage, containment)
                    report = ComparisonReport()
                    compare_sylph_profile_tsv_gz(golden, candidate, locators, locators, report, "sylph")
                    if mismatch is None:
                        self.assertTrue(report.ok, report.mismatches)
                    else:
                        self.assertEqual(len(report.mismatches), 1)
                        self.assertIn(mismatch, report.mismatches[0])

    def test_md5_producer_relative_and_directory_relative_keys(self):
        with tempfile.TemporaryDirectory() as tmp:
            index = Path(tmp) / "build/tethys/index"
            index.mkdir(parents=True)
            data = index / "config.json"
            data.write_bytes(b"config")
            digest = hashlib.md5(data.read_bytes()).hexdigest()
            for key in ("config.json", "build/tethys/index/config.json", "/task/build/tethys/index/config.json"):
                with self.subTest(key=key):
                    manifest = index / "md5hashes.json"
                    manifest.write_text(json.dumps({key: digest}))
                    report = ComparisonReport()
                    self.assertEqual(validate_md5hashes_json(index, report, "index"), {"config.json"})
                    self.assertTrue(report.ok, report.mismatches)
                    manifest.write_text(json.dumps({key: "0" * 32}))
                    report = ComparisonReport()
                    validate_md5hashes_json(index, report, "index")
                    self.assertIn("MD5 mismatch", report.mismatches[0])

    def test_pyrodigal_prefix_permutation_preserves_genes_and_all_other_fields(self):
        with tempfile.TemporaryDirectory() as tmp:
            golden, candidate = (Path(tmp) / name for name in ("golden.ffn", "candidate.ffn"))
            records = ">a_1 # 1 # 3 # 1 # ID=1_1;partial=00;\nATG\n>b_1 # 4 # 6 # -1 # ID=2_1;partial=00;\nCAT\n"
            swapped = records.replace("ID=1_", "ID=x_").replace("ID=2_", "ID=1_").replace("ID=x_", "ID=2_")
            golden.write_text(records)
            for change, valid in (
                (swapped, True),
                (swapped.replace("ID=2_1", "ID=1_1"), False),
                (swapped.replace("ID=2_1", "ID=2_2"), False),
                (swapped.replace("partial=00", "partial=10"), False),
                (swapped.replace("ATG", "ATA"), False),
                (swapped.replace(">a_1", ">a_2"), False),
            ):
                with self.subTest(change=change):
                    candidate.write_text(change)
                    report = ComparisonReport()
                    compare_fasta_files(golden, candidate, report, "genes.ffn")
                    self.assertEqual(report.ok, valid, report.mismatches)

    @unittest.skipUnless(all(find_spec(dep) for dep in TABULAR_DEPS), "numeric dependencies required")
    def test_salmon_bounds_require_cells_mass_rank_and_identical_nonfinite_masks(self):
        for metric, g, c, error in (
            ("number_of_reads", [2.0, 3.0], [2.001, 2.999], None),
            ("number_of_reads", [0.01, 0.2], [0.021, 0.189], None),
            ("number_of_reads", [10.0, 20.0], [10.0045, 20.0045], "read mass"),
            ("tpm", [7.062071, 1000.0], [7.843606, 1037.4], None),
            ("tpm", [7.062071, 1000.0], [7.843606, 1038.0], "outside tolerance"),
            ("number_of_reads", [10.0, 20.0], [10.1, 19.9], "outside tolerance"),
            ("tpm", [9.99, 10.0], [10.0, 9.99], "Spearman"),
            ("tpm", [float("inf")], [float("-inf")], "nonfinite"),
        ):
            with self.subTest(metric=metric, error=error):
                report = ComparisonReport()
                compare_salmon_estimates(g, c, metric, report, metric)
                if error:
                    self.assertIn(error, " ".join(report.mismatches))
                else:
                    self.assertTrue(report.ok, report.mismatches)

    def test_cluster_fasta_gff_kofam_manifest_preprocess_index_sylph_checkm2_comparators(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            g = tmp / "golden"
            c = tmp / "candidate"
            for side_root, asm_prefix, cds_prefix in (
                (g, "/local/genomes", "/local/work/prodigal"),
                (c, "s3://bucket/inputs/genomes", "s3://bucket/results/build/prodigal"),
            ):
                (side_root / "build" / "clusters").mkdir(parents=True)
                (side_root / "build" / "prodigal").mkdir(parents=True)
                (side_root / "build" / "kofam").mkdir(parents=True)
                (side_root / "build" / "tethys" / "preprocess").mkdir(parents=True)
                (side_root / "build" / "tethys" / "index" / "database").mkdir(parents=True)
                (side_root / "build" / "tethys" / "index" / "salmon_index").mkdir(parents=True)
                (side_root / "build" / "checkm2").mkdir(parents=True)
                (side_root / "profile" / "tax" / "mock A" / "output").mkdir(parents=True)

                (side_root / "build" / "clusters" / "genome_clusters.tsv").write_text(
                    "cluster_id\tmember_id\tpath\n"
                    f"PSLC-00001\tGCF_020181455.1.fna\t{asm_prefix}/GCF_020181455.1.fna\n"
                )
                (side_root / "build" / "clusters" / "representatives.tsv").write_text(
                    "cluster_id\trepresentative_id\tpath\n"
                    f"PSLC-00001\tGCF_020181455.1.fna\t{asm_prefix}/GCF_020181455.1.fna\n"
                )
                # Different line wrapping in FASTA must compare equal
                seq = "ACGTACGT\nTGCA" if side_root == g else "ACGTACGTTGCA"
                (side_root / "build" / "prodigal" / "GCF_020181455.1.ffn").write_text(f">gene1 # 1 # 12\n{seq}\n")
                (side_root / "build" / "prodigal" / "GCF_020181455.1.gff").write_text(
                    "##gff-version 3\ncontig1\tProdigal\tCDS\t1\t12\t10.0\t+\t0\tID=gene1\n"
                )
                (side_root / "build" / "kofam" / "GCF_020181455.1.kofam.tsv").write_text(
                    "# comment\n*\tgene1\tK00001\t100.0\t200.0\t1e-50\tdesc\n"
                )
                with gzip.open(side_root / "build" / "tethys" / "annotations.tsv.gz", "wt") as fh:
                    fh.write("id_gene\tid_feature\ngene1\tK00001\ngene1\tK00002\n")
                (side_root / "build" / "tethys" / "manifest.tsv").write_text(
                    f"GCF_020181455.1\t{asm_prefix}/GCF_020181455.1.fna\t{cds_prefix}/GCF_020181455.1.ffn\tPSLC-00001\n"
                )

                # Unordered feature sets in preprocess must match
                feat_literal = "{'K00001', 'K00002'}" if side_root == g else "{'K00002', 'K00001'}"
                with gzip.open(side_root / "build" / "tethys" / "preprocess" / "cds.fasta.gz", "wt") as fh:
                    fh.write(f">gene1 [id_genome=GCF_020181455.1][features={feat_literal}]\nACGTACGTTGCA\n")
                with gzip.open(side_root / "build" / "tethys" / "preprocess" / "feature_mapping.tsv.gz", "wt") as fh:
                    fh.write(f"gene1\t{feat_literal}\tGCF_020181455.1\tPSLC-00001\n")
                with gzip.open(side_root / "build" / "tethys" / "preprocess" / "genomes.tsv.gz", "wt") as fh:
                    fh.write(f"GCF_020181455.1\t{asm_prefix}/GCF_020181455.1.fna\n")

                # Index with differing timestamp/paths + consistent intra-run Sylph filepath
                idx_fp = (
                    "/local/genomes/GCF_020181455.1.fna"
                    if side_root == g
                    else "genomes/GCF_020181455.1.fna"
                )
                idx = side_root / "build" / "tethys" / "index"
                (idx / "config.json").write_text(
                    json.dumps(
                        {
                            "fasta_filepath": str(side_root / "cds.fasta.gz"),
                            "feature_mapping_filepath": str(side_root / "fm.tsv.gz"),
                            "contains_genome_cluster_mapping": True,
                            "contains_genome_filepaths": True,
                            "contains_pathways": True,
                            "number_of_genes": 1,
                            "number_of_genomes": 1,
                            "timestamp": "2026-12-10T00:00:00" if side_root == g else "2026-12-10T01:00:00",
                        }
                    )
                )
                with gzip.open(idx / "database" / "gene_to_data.pkl.gz", "wb") as fh:
                    pickle.dump({"gene1": {"features": {"K00001", "K00002"}, "id_genome": "GCF_020181455.1", "id_genome_cluster": "PSLC-00001"}}, fh)
                with gzip.open(idx / "database" / "genome_to_data.pkl.gz", "wb") as fh:
                    pickle.dump({"GCF_020181455.1": {"filepath": idx_fp, "id_genome_cluster": "PSLC-00001"}}, fh)
                _write_deterministic_gz(idx / "database" / "pathway_to_data.pkl.gz", b"frozen-pathway-db")
                (idx / "database" / "genomes.syldb").write_bytes(b"SYLDB")
                for fn in SALMON_INDEX_EXPECTED_FILES:
                    (idx / "salmon_index" / fn).write_bytes(b"X")

                # md5hashes.json self-consistent inside preprocess
                pre = side_root / "build" / "tethys" / "preprocess"
                md5s = {
                    rel: hashlib.md5((pre / rel).read_bytes()).hexdigest()
                    for rel in ("cds.fasta.gz", "feature_mapping.tsv.gz", "genomes.tsv.gz")
                }
                (pre / "md5hashes.json").write_text(json.dumps(md5s))

                # Sylph profile using exact intra-run idx_fp
                comp_ani = "99.50" if side_root == g else "99.5005"
                with gzip.open(side_root / "profile" / "tax" / "mock A" / "output" / "sylph_profile.tsv.gz", "wt") as fh:
                    fh.write(
                        "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\tANI_5-95_percentile\tContainment_ind\n"
                        f"reads_{side_root.name}.sylsp\t{idx_fp}\t50.0\t50.0\t{comp_ani}\t98.0-99.9\t100/100\n"
                    )

                # CheckM2 quality_report.tsv
                comp_val = "98.50" if side_root == g else "98.505"
                (side_root / "build" / "checkm2" / "quality_report.tsv").write_text(
                    "Name\tCompleteness\tContamination\tCompleteness_Model_Used\tTotal_Contigs\n"
                    f"GCF_020181455.1\t{comp_val}\t0.25\tNeural Network\t10\n"
                )

            g_asm_map = {"/local/genomes/GCF_020181455.1.fna": "GCF_020181455.1:shaA"}
            c_asm_map = {
                "s3://bucket/inputs/genomes/GCF_020181455.1.fna": "GCF_020181455.1:shaA",
                "genomes/GCF_020181455.1.fna": "GCF_020181455.1:shaA",
            }
            g_cds_map = {"/local/work/prodigal/GCF_020181455.1.ffn": f"GCF_020181455.1:{sha256_file(g / 'build/prodigal/GCF_020181455.1.ffn')}"}
            c_cds_map = {"s3://bucket/results/build/prodigal/GCF_020181455.1.ffn": f"GCF_020181455.1:{sha256_file(c / 'build/prodigal/GCF_020181455.1.ffn')}"}

            report = compare_run_outputs(
                g,
                c,
                golden_assembly_map=g_asm_map,
                candidate_assembly_map=c_asm_map,
                golden_cds_map=g_cds_map,
                candidate_cds_map=c_cds_map,
                skip_checkm2=False,
                expected_samples=("mock A",),
                expected_pathway_db_sha256=sha256_file(g / "build" / "tethys" / "index" / "database" / "pathway_to_data.pkl.gz"),
            )
            self.assertTrue(report.ok, report.mismatches)
            self.assertTrue(report.normalized_fields)

            # Negative check: renumbering cluster IDs MUST fail
            (c / "build" / "clusters" / "genome_clusters.tsv").write_text(
                "cluster_id\tmember_id\tpath\n"
                "PSLC-00002\tGCF_020181455.1.fna\ts3://bucket/inputs/genomes/GCF_020181455.1.fna\n"
            )
            bad_report = compare_run_outputs(
                g, c, golden_assembly_map=g_asm_map, candidate_assembly_map=c_asm_map,
                skip_checkm2=False, expected_samples=("mock A",),
            )
            self.assertFalse(bad_report.ok)
            self.assertTrue(any("genome_clusters.tsv" in m for m in bad_report.mismatches))

            # Negative check: broken intra-run Sylph Genome_file lookup MUST fail
            with gzip.open(c / "profile" / "tax" / "mock A" / "output" / "sylph_profile.tsv.gz", "wt") as fh:
                fh.write(
                    "Sample_file\tGenome_file\tTaxonomic_abundance\tSequence_abundance\tAdjusted_ANI\tANI_5-95_percentile\tContainment_ind\n"
                    "reads_c.sylsp\t/wrong/path/GCF_020181455.1.fna\t50.0\t50.0\t99.50\t98.0-99.9\t100/100\n"
                )
            bad_sylph = compare_run_outputs(
                g, c, golden_assembly_map=g_asm_map, candidate_assembly_map=c_asm_map,
                skip_checkm2=False, expected_samples=("mock A",),
            )
            self.assertTrue(any("intra-run genome_to_data" in m for m in bad_sylph.mismatches), bad_sylph.mismatches)

            # Negative check: tampered md5hashes.json MUST fail
            pre_md5 = c / "build" / "tethys" / "preprocess" / "md5hashes.json"
            tampered = json.loads(pre_md5.read_text())
            tampered["cds.fasta.gz"] = "0" * 32
            pre_md5.write_text(json.dumps(tampered))
            bad_md5 = compare_run_outputs(
                g, c, golden_assembly_map=g_asm_map, candidate_assembly_map=c_asm_map,
                skip_checkm2=False, expected_samples=("mock A",),
            )
            self.assertTrue(any("MD5 mismatch" in m for m in bad_md5.mismatches), bad_md5.mismatches)

    @unittest.skipUnless(all(find_spec(dep) for dep in TABULAR_DEPS), "pandas and pyarrow are required")
    def test_parquet_comparator_enforces_exact_discrete_and_continuous_tolerance(self):
        import pandas as pd

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            g_cont = tmp / "g_tpm.parquet"
            c_cont = tmp / "c_tpm.parquet"
            pd.DataFrame({"tpm": [10.0, 0.0]}, index=["g1", "g2"]).to_parquet(g_cont)
            pd.DataFrame({"tpm": [0.0, 10.0005]}, index=["g2", "g1"]).to_parquet(c_cont)
            rep = ComparisonReport()
            compare_parquet_tables(g_cont, c_cont, rep, "tpm", discrete=False)
            self.assertTrue(rep.ok, rep.mismatches)

            # Discrete prevalence must fail on even 1e-6 drift
            g_disc = tmp / "g_prev.parquet"
            c_disc = tmp / "c_prev.parquet"
            pd.DataFrame({"K00001": [1.0]}, index=["g1"]).to_parquet(g_disc)
            pd.DataFrame({"K00001": [1.000001]}, index=["g1"]).to_parquet(c_disc)
            rep_bad = ComparisonReport()
            compare_parquet_tables(g_disc, c_disc, rep_bad, "prev", discrete=True)
            self.assertFalse(rep_bad.ok)

    @unittest.skipUnless(all(find_spec(dep) for dep in NETCDF_DEPS), "xarray and h5netcdf are required")
    def test_netcdf_comparator_aligns_coordinates_and_rejects_mismatches(self):
        import xarray as xr

        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir)
            g_nc = tmp / "g.nc"
            c_nc = tmp / "c.nc"
            xr.Dataset(
                {
                    "tpm": (("samples", "genomes"), [[10.0], [20.0]]),
                    "prevalence": (("samples", "genomes"), [[1], [0]]),
                },
                coords={"samples": ["mock A", "mock-B"], "genomes": ["G1"]},
            ).to_netcdf(g_nc, engine="h5netcdf")
            # Reordered sample coordinate within tolerance
            xr.Dataset(
                {
                    "tpm": (("samples", "genomes"), [[20.001], [10.0]]),
                    "prevalence": (("samples", "genomes"), [[0], [1]]),
                },
                coords={"samples": ["mock-B", "mock A"], "genomes": ["G1"]},
            ).to_netcdf(c_nc, engine="h5netcdf")

            rep = ComparisonReport()
            compare_netcdf_files(g_nc, c_nc, rep, "feature.genomes.nc", expected_samples=("mock A", "mock-B"))
            self.assertTrue(rep.ok, rep.mismatches)


class B1HelperHarnessTests(unittest.TestCase):
    def test_b1_parent_to_child_contract_with_spaces_and_inline_pythonpath(self):
        """Self-test the B1 .command.run -> bash .command.sh contract harness offline."""
        missing_project_dir = Path("/nonexistent driver checkout/tethys nf with spaces")
        before_script = make_reference_b1_before_script(missing_project_dir)
        res = run_b1_parent_to_child_contract(before_script, missing_project_dir)
        self.assertEqual(res["returncode"], 0, res["stdout"])
        self.assertIn("STDIN_OK:imported-from-opt-tethys", res["stdout"])
        self.assertIn("DASH_C_OK:arg with space", res["stdout"])

        invocations = res["invocations"]
        # 8 cloud helpers + 1 inline PYTHONPATH + 1 exported PYTHONPATH + 1 downloader + stdin + -c + -m + unrelated = 15
        self.assertEqual(len(invocations), 15, invocations)

        # First 8 invocations: all 8 cloud helpers rewritten cleanly with untouched args
        for i, helper in enumerate(CLOUD_TRACKED_HELPERS):
            self.assertEqual(
                invocations[i]["argv"],
                [f"/opt/tethys/bin/{helper}", "--arg", "val with spaces", ""],
            )
            self.assertIn("/opt/tethys", invocations[i]["pythonpath"].split(os.pathsep))

        # Invocation 8: inline PYTHONPATH="$PROJ:${PYTHONPATH:-}" python "$PROJ/bin/tethys-preprocess.py" ...
        inline_inv = invocations[8]
        self.assertEqual(inline_inv["argv"], ["/opt/tethys/bin/tethys-preprocess.py", "--inline-pp", "sample A"])
        inline_pp_parts = inline_inv["pythonpath"].split(os.pathsep)
        self.assertIn(str(missing_project_dir), inline_pp_parts)
        self.assertIn("/opt/tethys", inline_pp_parts)

        # Invocation 9: exported PYTHONPATH="$PROJ:${PYTHONPATH:-}"
        exp_inv = invocations[9]
        self.assertEqual(exp_inv["argv"], ["/opt/tethys/bin/tethys-index.py", "--exported-pp", "index dir"])
        self.assertIn("/opt/tethys", exp_inv["pythonpath"].split(os.pathsep))

        # Invocation 10: downloader tested separately
        self.assertEqual(
            invocations[10]["argv"],
            [f"/opt/tethys/bin/{KOFAM_DOWNLOADER_HELPER}", "--outdir", "db dir"],
        )

        # Invocations 11-14: stdin, -c, -m, and unrelated script passed through unmodified
        self.assertEqual(invocations[11]["argv"], [])
        self.assertIn("STDIN_OK:", invocations[11]["stdin"])
        self.assertEqual(invocations[12]["argv"][0], "-c")
        self.assertEqual(invocations[13]["argv"][:2], ["-m", "json.tool"])
        self.assertTrue(invocations[14]["argv"][0].endswith("unrelated script.py"))
        self.assertEqual(invocations[14]["argv"][1:], ["--keep", "unchanged arg"])


@unittest.skipUnless(shutil.which("nextflow"), "Nextflow is required for config tests")
class LocalConfigPreservationTests(unittest.TestCase):
    def test_existing_local_profiles_stay_isolated_from_awsbatch_and_preserve_resources(self):
        with tempfile.TemporaryDirectory() as clean_cwd:
            combos = [None, "conda", "docker", "linux", "mac", "conda,linux", "conda,mac", "docker,linux", "docker,mac"]
            for profile in combos:
                with self.subTest(profile=profile or "<default>"):
                    proc = run_nextflow_config_flat(REPO, profile=profile, cwd=Path(clean_cwd))
                    self.assertEqual(proc.returncode, 0, proc.stdout)
                    cfg = parse_nextflow_flat_config(proc.stdout)

                    # AWS-only executor / B1 hooks must remain completely inert in all local profiles
                    self.assertNotEqual(cfg.get("process.executor"), "awsbatch")
                    for proc_name in AWS_PROCESS_CONTRACT:
                        directives = resolve_process_directives(cfg, proc_name)
                        self.assertNotEqual(directives.get("executor"), "awsbatch")
                        self.assertNotIn("/opt/tethys", str(directives.get("beforeScript", "")))

                    # Existing 10 process resource requests preserved
                    for proc_name, (cpus, mem_mib, hrs) in LOCAL_PROCESS_CONTRACT.items():
                        directives = resolve_process_directives(cfg, proc_name)
                        self.assertEqual(int(directives["cpus"]), cpus, f"{profile}:{proc_name} cpus")
                        self.assertEqual(parse_memory_mib(directives["memory"]), mem_mib, f"{profile}:{proc_name} mem")
                        if hrs is not None:
                            self.assertEqual(parse_duration_seconds(directives["time"]), hrs * 3600)

                    if profile and "docker" in profile.split(","):
                        self.assertIs(cfg.get("docker.enabled"), True)
                        self.assertIs(cfg.get("conda.enabled"), False)
                    if profile and "conda" in profile.split(","):
                        self.assertIs(cfg.get("conda.enabled"), True)

    def test_local_config_auto_include_preserved_for_local_and_avoided_from_clean_cwd(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir).resolve()
            repo_copy = tmp / "repo_copy"
            shutil.copytree(
                REPO,
                repo_copy,
                ignore=shutil.ignore_patterns(".git", "work", "results*", ".nextflow*", ".conda", "databases"),
            )
            (repo_copy / "conf" / "local.config").write_text("params.kofam_db = '/poison/local/kofam'\n")
            clean_cwd = tmp / "clean_cwd"
            clean_cwd.mkdir()

            # Launching from a clean CWD avoids loading repo_copy/conf/local.config (R11)
            clean_res = run_nextflow_config_flat(repo_copy, profile="docker,mac", cwd=clean_cwd)
            self.assertEqual(clean_res.returncode, 0, clean_res.stdout)
            self.assertNotEqual(parse_nextflow_flat_config(clean_res.stdout).get("params.kofam_db"), "/poison/local/kofam")

            # Launching from repo_copy preserves existing local.config auto-include for local profiles
            dirty_res = run_nextflow_config_flat(repo_copy, profile="docker,mac", cwd=repo_copy)
            self.assertEqual(dirty_res.returncode, 0, dirty_res.stdout)
            self.assertEqual(parse_nextflow_flat_config(dirty_res.stdout).get("params.kofam_db"), "/poison/local/kofam")


# ---------------------------------------------------------------------------
# AWS Batch Profile Contract & Safety Tests (offline; fail until AWS profile lands)
# ---------------------------------------------------------------------------


class _SubmitSpyHandler(http.server.BaseHTTPRequestHandler):
    recorded_requests: list[tuple[str, str]] = []

    def do_GET(self):
        self.recorded_requests.append(("GET", self.path))
        self.send_response(500)
        self.end_headers()

    def do_POST(self):
        self.recorded_requests.append(("POST", self.path))
        self.send_response(500)
        self.end_headers()

    def do_PUT(self):
        self.recorded_requests.append(("PUT", self.path))
        self.send_response(500)
        self.end_headers()

    def log_message(self, format, *args):
        return


@unittest.skipUnless(shutil.which("nextflow"), "Nextflow is required for AWS profile contract tests")
class AwsBatchProfileContractTests(unittest.TestCase):
    def test_awsbatch_profile_renders_required_settings_and_active_process_resources(self):
        with tempfile.TemporaryDirectory() as clean_cwd:
            images = {"TETHYS_AWS_BUILD_IMAGE": "build:test", "TETHYS_AWS_TETHYS_IMAGE": "tethys:test"}
            proc = run_nextflow_config_flat(REPO, profile="awsbatch", cwd=Path(clean_cwd), extra_env=images)
            self.assertEqual(proc.returncode, 0, proc.stdout)
            cfg = parse_nextflow_flat_config(proc.stdout)

            self.assertEqual(cfg.get("process.executor"), "awsbatch")
            self.assertIs(cfg.get("conda.enabled"), False)
            self.assertIs(cfg.get("docker.enabled"), False)
            self.assertEqual(cfg.get("aws.region"), "us-west-2")
            self.assertEqual(cfg.get("aws.batch.maxSpotAttempts"), 2)
            queue_size = cfg.get("executor.queueSize")
            self.assertIsNotNone(queue_size, "executor.queueSize must be bounded in awsbatch profile")
            self.assertGreaterEqual(int(queue_size), 1)
            self.assertLessEqual(int(queue_size), 8)

            group_containers: dict[str, set[str]] = {"build": set(), "tethys": set()}
            for proc_name, (img_group, cpus, mem_mib, hrs) in AWS_PROCESS_CONTRACT.items():
                directives = resolve_process_directives(cfg, proc_name)
                self.assertEqual(int(directives["cpus"]), cpus, f"{proc_name} cpus")
                self.assertEqual(parse_memory_mib(directives["memory"]), mem_mib, f"{proc_name} memory")
                self.assertEqual(parse_duration_seconds(directives["time"]), hrs * 3600, f"{proc_name} time")
                self.assertEqual(directives.get("errorStrategy"), "terminate", f"{proc_name} errorStrategy")
                self.assertEqual(int(directives.get("maxRetries", -1)), 0, f"{proc_name} maxRetries")
                container = str(directives.get("container") or "")
                self.assertTrue(container, f"{proc_name} missing container mapping")
                group_containers[img_group].add(container)

            self.assertEqual(group_containers, {"build": {"build:test"}, "tethys": {"tethys:test"}})
            self.assertNotIn("TETHYS_AWS_CHECKM2_IMAGE", proc.stdout)

    def test_awsbatch_b1_before_script_rewrites_helpers_across_parent_to_child_shell(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir).resolve()
            spaced_repo = tmp / "checkout with spaces"
            shutil.copytree(
                REPO,
                spaced_repo,
                ignore=shutil.ignore_patterns(".git", "work", "results*", ".nextflow*", ".conda", "databases"),
            )
            clean_cwd = tmp / "clean_launch"
            clean_cwd.mkdir()

            proc = run_nextflow_config_flat(spaced_repo, profile="awsbatch", cwd=clean_cwd)
            self.assertEqual(proc.returncode, 0, proc.stdout)
            cfg = parse_nextflow_flat_config(proc.stdout)

            # Remove the checkout before executing `.command.run` so no driver checkout exists on disk.
            shutil.rmtree(spaced_repo)

            tested_scripts: set[str] = set()
            for proc_name in HELPER_USING_PROCESSES:
                directives = resolve_process_directives(cfg, proc_name)
                before_script = directives.get("beforeScript")
                self.assertTrue(before_script, f"Missing B1 beforeScript for {proc_name} in awsbatch profile")
                if before_script in tested_scripts:
                    continue
                tested_scripts.add(before_script)
                res = run_b1_parent_to_child_contract(str(before_script), spaced_repo)
                self.assertEqual(res["returncode"], 0, f"{proc_name} beforeScript failed:\n{res['stdout']}")
                self.assertIn("STDIN_OK:imported-from-opt-tethys", res["stdout"])
                self.assertIn("DASH_C_OK:arg with space", res["stdout"])
                invocations = res["invocations"]
                for i, helper in enumerate(CLOUD_TRACKED_HELPERS):
                    self.assertEqual(
                        invocations[i]["argv"],
                        [f"/opt/tethys/bin/{helper}", "--arg", "val with spaces", ""],
                    )
                self.assertEqual(
                    invocations[8]["argv"],
                    ["/opt/tethys/bin/tethys-preprocess.py", "--inline-pp", "sample A"],
                )
                self.assertIn("/opt/tethys", invocations[8]["pythonpath"].split(os.pathsep))
                self.assertTrue(invocations[14]["argv"][0].endswith("unrelated script.py"))

    def test_awsbatch_stub_and_checkm2_guards_refuse_before_submission(self):
        _SubmitSpyHandler.recorded_requests = []
        with http.server.HTTPServer(("127.0.0.1", 0), _SubmitSpyHandler) as server:
            thread = threading.Thread(target=server.serve_forever, daemon=True)
            thread.start()
            try:
                self.check_no_submit_guards(server.server_port)
            finally:
                server.shutdown()
                thread.join()

    def check_no_submit_guards(self, port):
        cases = [
            (["-stub-run", "--skip_checkm2", "true"], "AWS Batch refuses -stub-run"),
            (["--skip_checkm2", "false"], "AWS Batch v1 requires --skip_checkm2 true"),
        ]
        for mode in ("build", "profile", "merge", "all"):
            for flags, error in cases:
                with self.subTest(mode=mode, flags=flags), tempfile.TemporaryDirectory() as launch:
                    cmd = [
                        "nextflow", "run", str(REPO / "main.nf"), "-ansi-log", "false", "-profile", "awsbatch",
                        "-w", "s3://dummy-bucket/work/guard", "--outdir", "s3://dummy-bucket/results/guard",
                        "--mode", mode, *flags,
                    ]
                    proc = subprocess.run(
                        cmd, cwd=launch, env=clean_offline_env({"AWS_ENDPOINT_URL": f"http://127.0.0.1:{port}"}),
                        text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=120,
                    )
                    self.assertNotEqual(proc.returncode, 0, proc.stdout)
                    self.assertIn(error, proc.stdout)
                    self.assertFalse(list(Path(launch).rglob(".command.run")))
                    self.assertEqual(_SubmitSpyHandler.recorded_requests, [])

    def test_awsbatch_rejects_local_paths_or_local_config_injection_before_submission(self):
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir).resolve()
            repo_copy = tmp / "repo_copy"
            shutil.copytree(
                REPO,
                repo_copy,
                ignore=shutil.ignore_patterns(".git", "work", "results*", ".nextflow*", ".conda", "databases"),
            )
            (repo_copy / "conf" / "local.config").write_text("params.kofam_db = '/local/host/kofam'\n")
            proc = subprocess.run(
                [
                    "nextflow", "run", str(repo_copy / "main.nf"),
                    "-ansi-log", "false",
                    "-profile", "awsbatch",
                    "--mode", "build",
                    "--genomes_dir", "s3://dummy-bucket/inputs/genomes",
                    "--skip_checkm2", "true",
                    "-w", "s3://dummy-bucket/work/local-leak",
                    "--outdir", "s3://dummy-bucket/results/local-leak",
                ],
                cwd=str(repo_copy),
                env=clean_offline_env(),
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=120,
            )
            self.assertNotEqual(proc.returncode, 0, proc.stdout)
            self.assertNotIn("Unknown configuration profile", proc.stdout, proc.stdout)
            self.assertRegex(proc.stdout, r"(?i)(s3://|kofam_db|local)", proc.stdout)
            self.assertEqual(list(repo_copy.glob("work/*/*/.command.run")), [])


@unittest.skipUnless(shutil.which("nextflow"), "Nextflow is required for path and cloud module tests")
class PathAndCloudModuleContractTests(unittest.TestCase):
    def test_main_nf_path_helpers_kofam_release_and_s3_samplesheet_resolution(self):
        """Verify F-04a, F-04b, F-10.1, and G-04 directly against main.nf helper functions."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir).resolve()
            bracket_dir = tmp / "batch[1]"
            kofam_ok = bracket_dir / "kofam_ok"
            kofam_ok.mkdir(parents=True)
            (kofam_ok / "profiles.tar.gz").write_bytes(b"archive")
            (kofam_ok / "ko_list").write_text("knum\tthreshold\nK00001\t100.0\n", encoding="utf-8")

            kofam_incomplete = bracket_dir / "kofam_incomplete"
            kofam_incomplete.mkdir(parents=True)
            (kofam_incomplete / "profiles.tar.gz").write_bytes(b"archive")

            reads_dir = bracket_dir / "reads"
            reads_dir.mkdir(parents=True)
            local_r1 = reads_dir / "sample_R1.fastq.gz"
            local_r1.write_bytes(b"\x1f\x8b")
            local_sheet = bracket_dir / "samplesheet.csv"
            local_sheet.write_text("sample_id,fastq_1,fastq_2\n", encoding="utf-8")

            # Shadow file in CWD that a non-file-scheme samplesheet relative entry MUST NOT bind to (B8 / G-04).
            launch = tmp / "launch_cwd"
            (launch / "reads").mkdir(parents=True)
            (launch / "reads" / "shadow_R1.fastq.gz").write_bytes(b"\x1f\x8b")

            # Real JDK ZipFileSystem Path (scheme == 'jar' != 'file') exercises non-file provider resolution offline.
            remote_zip = tmp / "remote_provider.zip"
            with zipfile.ZipFile(remote_zip, "w") as zf:
                zf.writestr("inputs/fix/samplesheet.csv", "sample_id,fastq_1,fastq_2\n")
                zf.writestr("inputs/fix/reads/remote_R1.fastq.gz", "REMOTE")

            probe_nf = tmp / "path_helpers_probe.nf"
            probe_nf.write_text(
                f"""nextflow.enable.types = true
include {{ pathLocator; stripTrailingSlashes; resolveKofamRelease; resolveSamplesheetFile }} from '{REPO / "main.nf"}'

def captureError(fn) {{
  try {{
    fn.call()
    return ''
  }} catch (Throwable ex) {{
    return (ex.cause?.message ?: ex.message).toString()
  }}
}}

workflow {{
  // F-04b: trailing-slash normalization preserves scheme roots and strips redundant slashes
  assert stripTrailingSlashes('s3://bucket/results/val1///') == 's3://bucket/results/val1'
  assert stripTrailingSlashes('s3://bucket/inputs/genomes/') == 's3://bucket/inputs/genomes'
  assert stripTrailingSlashes('/tmp/local/out/') == '/tmp/local/out'
  assert stripTrailingSlashes('/') == '/'
  assert stripTrailingSlashes('s3://') == 's3://'

  // F-04a + F-10.1: resolveKofamRelease handles glob metacharacters '[1]' + trailing slash and rejects missing members
  def ok = resolveKofamRelease('{kofam_ok}/')
  assert ok.archive.name == 'profiles.tar.gz'
  assert ok.ko_list.name == 'ko_list'

  def missingErr = captureError({{ -> resolveKofamRelease('{kofam_incomplete}/') }})
  assert missingErr.contains('Missing frozen KOfam object') && missingErr.contains('ko_list')

  // F-10.1: local samplesheet direct and relative lookup with '[1]' metacharacters
  def sheetPath = file('{local_sheet}', glob: false)
  assert resolveSamplesheetFile(sheetPath, '{local_r1}', 'fastq_1') == file('{local_r1}', glob: false)
  assert resolveSamplesheetFile(sheetPath, 'reads/sample_R1.fastq.gz', 'fastq_1') == file('{local_r1}', glob: false)

  // B8 / G-04: non-file provider samplesheet must NOT resolve relative path against CWD shadow file, and must reject /local paths
  def remoteFs = java.nio.file.FileSystems.newFileSystem(file('{remote_zip}', glob: false))
  def remoteSheet = remoteFs.getPath('/inputs/fix/samplesheet.csv')
  assert remoteSheet.scheme != 'file'
  def resolvedRemote = resolveSamplesheetFile(remoteSheet, 'reads/remote_R1.fastq.gz', 'fastq_1')
  assert resolvedRemote.scheme == remoteSheet.scheme
  assert pathLocator(resolvedRemote).endsWith('/inputs/fix/reads/remote_R1.fastq.gz')

  def shadowErr = captureError({{ -> resolveSamplesheetFile(remoteSheet, 'reads/shadow_R1.fastq.gz', 'fastq_1') }})
  assert shadowErr.contains('path not found')

  def hostLeakErr = captureError({{ -> resolveSamplesheetFile(remoteSheet, '{local_r1}', 'fastq_1') }})
  assert hostLeakErr.contains('path not found')
  remoteFs.close()
  println 'PATH_HELPERS_OK'
}}
""",
                encoding="utf-8",
            )

            proc = subprocess.run(
                ["nextflow", "run", str(probe_nf), "-ansi-log", "false", "-w", str(tmp / "work")],
                cwd=str(launch),
                env=clean_offline_env(),
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=120,
            )
            self.assertEqual(proc.returncode, 0, proc.stdout)
            self.assertIn("PATH_HELPERS_OK", proc.stdout)

    def test_trailing_slashes_glob_chars_and_empty_index_revision_across_modes(self):
        """Verify F-04b, F-04c, F-10.1, and G-04 through real main.nf profile and merge runs."""
        with tempfile.TemporaryDirectory() as tmpdir:
            root = Path(tmpdir).resolve() / "run[1]"
            root.mkdir(parents=True)
            shutil.copy(REPO / "main.nf", root)
            shutil.copytree(REPO / "modules", root / "modules")
            (root / "nextflow.config").write_text("process.cpus = 1\n", encoding="utf-8")

            scripts = root / "bin"
            scripts.mkdir()
            (scripts / "python").symlink_to(sys.executable)
            for name in ("taxonomy", "pathway"):
                (scripts / f"tethys-profile-{name}.py").write_text(
                    "import argparse\nfrom pathlib import Path\n"
                    "p = argparse.ArgumentParser()\n"
                    "p.add_argument('-1', type=Path, dest='r1'); p.add_argument('-2', type=Path, dest='r2')\n"
                    "p.add_argument('-n'); p.add_argument('-d', type=Path); p.add_argument('-o', type=Path)\n"
                    "a, _ = p.parse_known_args()\n"
                    "assert (a.d / 'config.json').is_file()\n"
                    "out = a.o / a.n / 'output'\nout.mkdir(parents=True)\n"
                    "(out / 'table.tsv').write_text(a.r1.read_text() + ':' + a.r2.read_text())\n",
                    encoding="utf-8",
                )
            (scripts / "tethys-merge.py").write_text(
                "import argparse\nfrom pathlib import Path\n"
                "p = argparse.ArgumentParser()\n"
                "p.add_argument('--taxonomic_profiling_directory', type=Path)\n"
                "p.add_argument('--pathway_profiling_directory', type=Path)\n"
                "p.add_argument('--index_directory', type=Path)\n"
                "p.add_argument('--output_directory', type=Path)\n"
                "a, _ = p.parse_known_args()\n"
                "marker = 'with-index' if (a.index_directory and (a.index_directory / 'config.json').is_file()) else 'no-index'\n"
                "(a.output_directory / 'merged.nc').write_text(marker)\n",
                encoding="utf-8",
            )

            reads_dir = root / "reads[1]"
            reads_dir.mkdir()
            (reads_dir / "r1.fq").write_text("F", encoding="utf-8")
            (reads_dir / "r2.fq").write_text("R", encoding="utf-8")
            sheet = reads_dir / "samplesheet.csv"
            sheet.write_text("sample_id,fastq_1,fastq_2\nmock A,r1.fq,r2.fq\n", encoding="utf-8")

            empty_index = root / "empty_index"
            empty_index.mkdir()
            outdir = root / "results[1]"
            env = clean_offline_env({"PATH": f"{Path(sys.executable).parent}:{os.environ.get('PATH', '')}"})

            # F-04c: empty index directory MUST fail with empty index revision error
            bad_empty = subprocess.run(
                [
                    "nextflow", "run", "main.nf", "-ansi-log", "false",
                    "--mode", "profile",
                    "--samplesheet", str(sheet),
                    "--index_dir", f"{empty_index}/",
                    "--outdir", f"{outdir}/",
                ],
                cwd=str(root),
                env=env,
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=120,
            )
            self.assertNotEqual(bad_empty.returncode, 0, bad_empty.stdout)
            self.assertIn("Index revision", bad_empty.stdout)
            self.assertIn("is empty.", bad_empty.stdout)

            # F-04b + F-10.1: populated index + trailing slashes + '[1]' glob metacharacters succeed in profile & merge
            valid_index = root / "index[1]"
            valid_index.mkdir()
            (valid_index / "config.json").write_text("{}", encoding="utf-8")
            ok_prof = subprocess.run(
                [
                    "nextflow", "run", "main.nf", "-ansi-log", "false",
                    "--mode", "profile",
                    "--samplesheet", str(sheet),
                    "--index_dir", f"{valid_index}///",
                    "--outdir", f"{outdir}///",
                ],
                cwd=str(root),
                env=env,
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=120,
            )
            self.assertEqual(ok_prof.returncode, 0, ok_prof.stdout)
            self.assertEqual((outdir / "artifacts" / "merged.nc").read_text(), "with-index")

            # Standalone merge with trailing slash on --outdir discovers default build/tethys/index cleanly (F-04b)
            default_idx = outdir / "build" / "tethys" / "index"
            default_idx.mkdir(parents=True)
            (default_idx / "config.json").write_text("{}", encoding="utf-8")
            ok_merge = subprocess.run(
                [
                    "nextflow", "run", "main.nf", "-ansi-log", "false",
                    "--mode", "merge",
                    "--outdir", f"{outdir}///",
                ],
                cwd=str(root),
                env=env,
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=120,
            )
            self.assertEqual(ok_merge.returncode, 0, ok_merge.stdout)
            self.assertEqual((outdir / "artifacts" / "merged.nc").read_text(), "with-index")

    def test_cloud_module_branches_execute_offline(self):
        """Execute cloud script: branches of all 6 modified modules offline (G-02, B3-B7, R8)."""
        with tempfile.TemporaryDirectory() as tmpdir:
            tmp = Path(tmpdir).resolve()
            shutil.copytree(REPO / "modules", tmp / "modules")
            scripts = tmp / "bin"
            scripts.mkdir()
            shutil.copy(REPO / "bin" / "tethys-build-manifest.py", scripts)

            # Mock bioinformatics binaries on PATH for cloud module branch execution
            mock_bin = tmp / "mock_bin"
            mock_bin.mkdir()
            (mock_bin / "python").symlink_to(sys.executable)
            (mock_bin / "hmmstat").write_text("#!/bin/sh\nexit 0\n", encoding="utf-8")
            (mock_bin / "hmmstat").chmod(0o755)
            (mock_bin / "exec_annotation").write_text(
                "#!/usr/bin/env python\nimport sys\nfrom pathlib import Path\n"
                "args = sys.argv[1:]\n"
                "prof = Path(args[args.index('--profile') + 1])\n"
                "ko = Path(args[args.index('--ko-list') + 1])\n"
                "out = Path(args[args.index('-o') + 1])\n"
                "assert (prof / 'K00001.hmm').is_file() and ko.is_file()\n"
                "out.write_text('*\\tgene1\\tK00001\\t100\\t200\\t1e-20\\tdesc\\n')\n",
                encoding="utf-8",
            )
            (mock_bin / "exec_annotation").chmod(0o755)
            (mock_bin / "pykofamsearch").write_text(
                "#!/usr/bin/env python\nimport sys\nfrom pathlib import Path\n"
                "args = sys.argv[1:]\n"
                "db = Path(args[args.index('-d') + 1])\n"
                "out = Path(args[args.index('-o') + 1])\n"
                "assert (db / 'profiles' / 'K00001.hmm').is_file() and (db / 'ko_list').is_file()\n"
                "out.write_text('gene2\\tK00002\\n')\n",
                encoding="utf-8",
            )
            (mock_bin / "pykofamsearch").chmod(0o755)
            (mock_bin / "checkm2").write_text(
                "#!/bin/sh\nset -eu\n"
                "while [ $# -gt 0 ]; do\n"
                "  case \"$1\" in -i) in_dir=$2; shift;; -o) out_dir=$2; shift;; --database_path) db=$2; shift;; esac\n"
                "  shift\n"
                "done\n"
                "test -f \"$db\" && test -f \"$in_dir/g1.faa\" && test -f \"$in_dir/g2.faa\"\n"
                "printf 'Name\\tCompleteness\\ng1\\t99.0\\ng2\\t98.0\\n' > \"$out_dir/quality_report.tsv\"\n",
                encoding="utf-8",
            )
            (mock_bin / "checkm2").chmod(0o755)

            (scripts / "tethys-index.py").write_text(
                "import argparse, csv\nfrom pathlib import Path\n"
                "p = argparse.ArgumentParser()\n"
                "p.add_argument('-f'); p.add_argument('-m'); p.add_argument('-g'); p.add_argument('-d'); p.add_argument('-p')\n"
                "p.add_argument('--pathway_database', required=True)\n"
                "a = p.parse_args()\n"
                "with open(a.g) as fh:\n"
                "    rows = list(csv.reader(fh, delimiter='\\t'))\n"
                "# Excluded genome g2 MUST NOT appear in staged-genomes.tsv (B4 / G-02)\n"
                "assert rows == [['g1', 'genomes/g1.fna']], rows\n"
                "assert Path('genomes/g1.fna').is_file()\n"
                "assert Path(a.pathway_database).read_bytes() == b'frozen-pathway-bytes'\n"
                "idx = Path(a.d); idx.mkdir(parents=True)\n"
                "(idx / 'config.json').write_text('{}')\n",
                encoding="utf-8",
            )

            # Materialize 500 minimal valid HMMs in profiles.tar.gz + ko_list + checkm2.dmnd + pathway.pkl.gz
            archive_path = tmp / "profiles.tar.gz"
            hmm_bytes = b"HMMER3/f [3.4]\nNAME  K00001\nLENG  10\n//\n"
            with tarfile.open(archive_path, "w:gz") as tf:
                for idx in range(1, 501):
                    info = tarfile.TarInfo(name=f"profiles/K{idx:05d}.hmm")
                    info.size = len(hmm_bytes)
                    tf.addfile(info, io.BytesIO(hmm_bytes))
            ko_list_path = tmp / "ko_list"
            ko_list_path.write_text("knum\tthreshold\tscore_type\nK00001\t100.0\tfull\n", encoding="utf-8")
            dmnd_path = tmp / "frozen.dmnd"
            dmnd_path.write_bytes(b"DIAMOND-DB")
            pathway_path = tmp / "pathway with spaces.pkl.gz"
            pathway_path.write_bytes(b"frozen-pathway-bytes")

            # Inputs for cloud BUILD_MANIFEST, KOFAM_SCAN, CHECKM2, and TETHYS_INDEX (with g2 dropped in preprocess)
            for gid in ("g1", "g2"):
                (tmp / f"{gid}.fna").write_text(f">{gid}\nACGT\n", encoding="utf-8")
                (tmp / f"{gid}.faa").write_text(f">{gid}_1\nMK\n", encoding="utf-8")
                (tmp / f"{gid}.ffn").write_text(f">{gid}_1\nATGAAA\n", encoding="utf-8")
            (tmp / "clusters.tsv").write_text(
                "cluster_id\tmember_id\tpath\nPSLC-00001\tg1.fna\tg1.fna\nPSLC-00002\tg2.fna\tg2.fna\n",
                encoding="utf-8",
            )
            pre = tmp / "preprocess"
            pre.mkdir()
            _write_deterministic_gz(pre / "cds.fasta.gz", b">g1_1\nATGAAA\n")
            _write_deterministic_gz(pre / "feature_mapping.tsv.gz", b"g1_1\t{'K00001'}\tg1\tPSLC-00001\n")
            # Only g1 is retained in preprocess/genomes.tsv.gz; g2 was excluded (0 features)
            _write_deterministic_gz(pre / "genomes.tsv.gz", b"g1\ts3://bucket/inputs/genomes/g1.fna\n")

            harness_nf = tmp / "cloud_modules_probe.nf"
            harness_nf.write_text(
                """nextflow.enable.types = true
include { VERIFY_KOFAM_DB } from './modules/verify_kofam_db.nf'
include { KOFAM_SCAN } from './modules/kofam_scan.nf'
include { VERIFY_CHECKM2_DB } from './modules/verify_checkm2_db.nf'
include { CHECKM2 } from './modules/checkm2.nf'
include { BUILD_MANIFEST } from './modules/build_manifest.nf'
include { TETHYS_INDEX } from './modules/tethys_index.nf'

params {
  outdir: String = 's3://dummy-bucket/results/val1///'
  use_explicit_pathway: Boolean = true
}

workflow {
  arch = channel.value(file('profiles.tar.gz', checkIfExists: true, glob: false))
  ko = channel.value(file('ko_list', checkIfExists: true, glob: false))
  kdb = VERIFY_KOFAM_DB(channel.value('s3://dummy-bucket/references/kofam/v1'), arch, ko)
  scans = channel.of(
    tuple(file('g1.faa', checkIfExists: true), 'kofamscan'),
    tuple(file('g2.faa', checkIfExists: true), 'pykofamsearch')
  ).combine(kdb).map { faa, backend, dir -> tuple(faa, dir, backend) }
  KOFAM_SCAN(scans, arch, ko)

  dmnd = channel.value(file('frozen.dmnd', checkIfExists: true, glob: false))
  cdb = VERIFY_CHECKM2_DB(channel.value('s3://dummy-bucket/references/checkm2/frozen.dmnd'), dmnd)
  cinput = channel.value([file('g1.faa', checkIfExists: true), file('g2.faa', checkIfExists: true)]).combine(cdb)
  CHECKM2(cinput, dmnd)

  BUILD_MANIFEST(
    channel.value(['s3://dummy-bucket/inputs/genomes/g1.fna', 's3://dummy-bucket/inputs/genomes/nested/g2.fna']),
    channel.value([file('g1.ffn', checkIfExists: true), file('g2.ffn', checkIfExists: true)]),
    channel.value(file('clusters.tsv', checkIfExists: true))
  )

  pw = channel.value(params.use_explicit_pathway ? file('pathway with spaces.pkl.gz', checkIfExists: true, glob: false) : null)
  TETHYS_INDEX(
    channel.value(file('preprocess', checkIfExists: true)),
    channel.value([file('g1.fna', checkIfExists: true), file('g2.fna', checkIfExists: true)]),
    pw
  )
}
""",
                encoding="utf-8",
            )
            local_override_cfg = tmp / "cloud_branch_local.config"
            local_override_cfg.write_text(
                "profiles { awsbatch { process.executor = 'local'; process.cpus = 1 } }\n"
                "process.'withName:.*'.publishDir = [enabled: false]\n",
                encoding="utf-8",
            )

            hashes_env = {
                "PATH": f"{mock_bin}:{os.environ.get('PATH', '/usr/bin:/bin')}",
                "TETHYS_KOFAM_PROFILES_SHA256": sha256_file(archive_path),
                "TETHYS_KOFAM_KO_LIST_SHA256": sha256_file(ko_list_path),
                "TETHYS_CHECKM2_SHA256": sha256_file(dmnd_path),
                "TETHYS_PATHWAY_DB_SHA256": sha256_file(pathway_path),
            }
            ok = subprocess.run(
                [
                    "nextflow", "run", str(harness_nf),
                    "-c", str(local_override_cfg),
                    "-profile", "awsbatch",
                    "-ansi-log", "false",
                    "-w", str(tmp / "work_ok"),
                ],
                cwd=str(tmp),
                env=clean_offline_env(hashes_env),
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=120,
            )
            self.assertEqual(ok.returncode, 0, ok.stdout)

            # Verify cloud BUILD_MANIFEST rewrote column 3 to normalized durable S3 URIs without double slashes
            manifests = list((tmp / "work_ok").glob("*/*/build/tethys/manifest.tsv"))
            self.assertEqual(len(manifests), 1, manifests)
            manifest_rows = [
                line.split("\t")
                for line in manifests[0].read_text().splitlines()
                if line.strip()
            ]
            self.assertEqual(
                manifest_rows,
                [
                    [
                        "g1",
                        "s3://dummy-bucket/inputs/genomes/g1.fna",
                        "s3://dummy-bucket/results/val1/build/prodigal/g1.ffn",
                        "PSLC-00001",
                    ],
                    [
                        "g2",
                        "s3://dummy-bucket/inputs/genomes/nested/g2.fna",
                        "s3://dummy-bucket/results/val1/build/prodigal/g2.ffn",
                        "PSLC-00002",
                    ],
                ],
            )
            self.assertEqual(len(list((tmp / "work_ok").glob("*/*/build/kofam/g1.kofam.tsv"))), 1)
            self.assertEqual(len(list((tmp / "work_ok").glob("*/*/build/kofam/g2.kofam.tsv"))), 1)
            self.assertEqual(len(list((tmp / "work_ok").glob("*/*/build/checkm2/quality_report.tsv"))), 1)
            self.assertEqual(len(list((tmp / "work_ok").glob("*/*/build/tethys/index/config.json"))), 1)

            # R8 / B7 / G-02: when --pathway_db is omitted and packaged resource is absent, TETHYS_INDEX fails offline
            fake_pkg_root = tmp / "fake_site_packages"
            (fake_pkg_root / "kegg_pathway_profiler").mkdir(parents=True)
            (fake_pkg_root / "kegg_pathway_profiler" / "__init__.py").write_text("", encoding="utf-8")
            missing_pw = subprocess.run(
                [
                    "nextflow", "run", str(harness_nf),
                    "-c", str(local_override_cfg),
                    "-profile", "awsbatch",
                    "-ansi-log", "false",
                    "--use_explicit_pathway", "false",
                    "-w", str(tmp / "work_missing_pw"),
                ],
                cwd=str(tmp),
                env=clean_offline_env({**hashes_env, "PYTHONPATH": str(fake_pkg_root)}),
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                timeout=120,
            )
            self.assertNotEqual(missing_pw.returncode, 0, missing_pw.stdout)
            self.assertIn("Missing frozen pathway database", missing_pw.stdout)


# ---------------------------------------------------------------------------
# Env-Gated Real Fixture, Golden Equivalence, and Live AWS Acceptance Tests
# ---------------------------------------------------------------------------


class GatedAcceptanceTests(unittest.TestCase):
    @unittest.skipUnless(
        os.environ.get("TETHYS_AWS_FIXTURE_DIR"),
        "Set TETHYS_AWS_FIXTURE_DIR to validate the materialized PRJNA747117 frozen fixture",
    )
    def test_materialized_real_fixture_matches_frozen_spec(self):
        fixture_dir = Path(os.environ["TETHYS_AWS_FIXTURE_DIR"])
        manifest_path = os.environ.get("TETHYS_AWS_FIXTURE_MANIFEST")
        expected = json.loads(Path(manifest_path).read_text()) if manifest_path else None
        validate_frozen_fixture_directory(
            fixture_dir,
            expected_pairs=FROZEN_EXPECTED_PAIRS,
            expected_manifest=expected,
        )

    @unittest.skipUnless(
        os.environ.get("TETHYS_GOLDEN_DIR") and os.environ.get("TETHYS_CANDIDATE_DIR"),
        "Set TETHYS_GOLDEN_DIR and TETHYS_CANDIDATE_DIR to run Layer 2 golden equivalence comparison",
    )
    def test_golden_vs_candidate_directory_equivalence(self):
        golden_dir = Path(os.environ["TETHYS_GOLDEN_DIR"])
        candidate_dir = Path(os.environ["TETHYS_CANDIDATE_DIR"])
        if os.environ.get("TETHYS_COMPARE_MODE") == "profile":
            report = compare_profile_only_outputs(golden_dir, candidate_dir)
            self.assertTrue(report.ok, "\n".join(report.mismatches))
            return
        locator_map_path = os.environ.get("TETHYS_LOCATOR_MAPS_JSON")
        if not locator_map_path:
            self.fail("Set TETHYS_LOCATOR_MAPS_JSON with golden/candidate assembly and CDS locator->hash maps")
        maps = json.loads(Path(locator_map_path).read_text())
        skip_checkm2 = os.environ.get("TETHYS_COMPARE_SKIP_CHECKM2", "true").lower() in {"1", "true", "yes"}
        report = compare_run_outputs(
            golden_dir,
            candidate_dir,
            golden_assembly_map=maps["golden_assembly_map"],
            candidate_assembly_map=maps["candidate_assembly_map"],
            golden_cds_map=maps["golden_cds_map"],
            candidate_cds_map=maps["candidate_cds_map"],
            skip_checkm2=skip_checkm2,
            expected_pathway_db_sha256=os.environ.get("TETHYS_PATHWAY_DB_SHA256"),
        )
        self.assertTrue(report.ok, "\n".join(report.mismatches))

    @unittest.skipUnless(
        os.environ.get("TETHYS_TRACE_FILE"),
        "Set TETHYS_TRACE_FILE (and optional TETHYS_TRACE_MODE / TETHYS_TRACE_CACHED) to validate trace counts",
    )
    def test_recorded_trace_matches_expected_logical_counts(self):
        trace_path = Path(os.environ["TETHYS_TRACE_FILE"])
        mode = os.environ.get("TETHYS_TRACE_MODE", "all")
        skip_checkm2 = os.environ.get("TETHYS_COMPARE_SKIP_CHECKM2", "true").lower() in {"1", "true", "yes"}
        expect_cached = os.environ.get("TETHYS_TRACE_CACHED", "false").lower() in {"1", "true", "yes"}
        records = parse_nextflow_trace(trace_path.read_text(encoding="utf-8"), trace_path.parent / "work")
        errors = validate_trace_logical_tasks(
            records,
            mode=mode,
            skip_checkm2=skip_checkm2,
            expect_all_cached=expect_cached,
        )
        self.assertEqual(errors, [], "\n".join(errors))

    @unittest.skipUnless(
        os.environ.get("TETHYS_AWS_LIVE_ACCEPTANCE") == "1",
        "Paid/live AWS Batch verification is gated behind TETHYS_AWS_LIVE_ACCEPTANCE=1",
    )
    def test_live_aws_batch_scale_to_zero_evidence(self):
        queue = os.environ.get("TETHYS_AWS_QUEUE")
        ce = os.environ.get("TETHYS_AWS_CE")
        region = os.environ.get("TETHYS_AWS_REGION", "us-west-2")
        if not queue or not ce:
            self.fail("Set TETHYS_AWS_QUEUE and TETHYS_AWS_CE for live scale-to-zero verification")
        if not shutil.which("aws"):
            self.fail("AWS CLI is required for live AWS Batch verification")

        for state in ("SUBMITTED", "PENDING", "RUNNABLE", "STARTING", "RUNNING"):
            res = subprocess.run(
                ["aws", "batch", "list-jobs", "--region", region, "--job-queue", queue, "--job-status", state, "--output", "json"],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                check=True,
            )
            payload = json.loads(res.stdout)
            self.assertEqual(payload.get("jobSummaryList", []), [], f"Active jobs remain in state {state}")

        ce_res = subprocess.run(
            ["aws", "batch", "describe-compute-environments", "--region", region, "--compute-environments", ce, "--output", "json"],
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=True,
        )
        ces = json.loads(ce_res.stdout).get("computeEnvironments", [])
        self.assertEqual(len(ces), 1, f"Expected 1 compute environment for {ce}")
        resources = ces[0].get("computeResources", {})
        self.assertEqual(resources.get("minvCpus"), 0)
        self.assertEqual(resources.get("desiredvCpus"), 0)


if __name__ == "__main__":
    unittest.main()
