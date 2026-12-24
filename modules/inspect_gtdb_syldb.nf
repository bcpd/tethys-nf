nextflow.enable.types = true

process INSPECT_GTDB_SYLDB {
  tag "gtdb_syldb"
  label 'INSPECT_GTDB_SYLDB'
  conda "${projectDir}/envs/tethys.yml"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true

  input:
  gtdb_syldb: Path
  syldb_revision: List<String>
  full_db_checksum: Boolean

  stage:
  stageAs gtdb_syldb, 'gtdb.syldb'

  output:
  inspect_json: Path = file('build/prefilter/syldb_inspect.json')

  script:
  def fullFlag = full_db_checksum ? 'True' : 'False'
  """
  set -euo pipefail
  export PYTHONPATH="${projectDir}:\${PYTHONPATH:-}"
  mkdir -p build/prefilter

  python - "${fullFlag}" <<'PY'
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path
from tethys.annotations import compute_file_fingerprint

full_checksum = sys.argv[1] == 'True'
syldb = Path('gtdb.syldb')
if not syldb.is_file() or syldb.stat().st_size == 0:
    raise ValueError('GTDB .syldb sketch is missing or empty')

sylph = shutil.which('sylph')
if not sylph:
    raise FileNotFoundError('sylph executable not found on PATH')

insp = subprocess.run([sylph, 'inspect', str(syldb)], capture_output=True, text=True)
if insp.returncode != 0:
    raise RuntimeError(
        f'sylph inspect failed (exit {insp.returncode}): {(insp.stderr or insp.stdout).strip()}'
    )

raw_lines = [l for l in insp.stdout.splitlines() if l.strip()]
if not raw_lines:
    raise ValueError('sylph inspect produced empty output')

meta = {}
# Support Sylph 0.7 YAML output (e.g. "c: 200", "k: 31", "min_spacing_parameter: 30")
yaml_kv_re = re.compile(r'^[\\s-]*([A-Za-z0-9_.-]+)\\s*:\\s*(.+?)\\s*\$')
CRITICAL_KEYS = {'k', 'kmer_size', 'c', 'compression_parameter', 'min_spacing_parameter', 'Min_spacing'}
for line in raw_lines:
    m = yaml_kv_re.match(line)
    if m:
        key, val = m.group(1), m.group(2).strip().strip('"').strip("'")
        if key in meta and key in CRITICAL_KEYS and meta[key] != val:
            raise ValueError(f'Conflicting values for {key!r} in sylph inspect output: {meta[key]!r} vs {val!r}')
        meta.setdefault(key, val)

# Fallback for legacy 2-line TSV inspect output
if ('k' not in meta or 'c' not in meta) and len(raw_lines) >= 2 and '\\t' in raw_lines[0]:
    hdr = [h.strip() for h in raw_lines[0].split('\\t')]
    vals = [v.strip() for v in raw_lines[1].split('\\t')]
    for h, v in zip(hdr, vals):
        meta.setdefault(h, v)

# Normalize common Sylph field aliases
if 'k' not in meta and 'kmer_size' in meta:
    meta['k'] = meta['kmer_size']
if 'c' not in meta and 'compression_parameter' in meta:
    meta['c'] = meta['compression_parameter']
if 'min_spacing_parameter' not in meta and 'Min_spacing' in meta:
    meta['min_spacing_parameter'] = meta['Min_spacing']

if 'k' not in meta or 'c' not in meta or 'min_spacing_parameter' not in meta:
    raise ValueError(
        f'Could not parse required k, c, and min_spacing_parameter from sylph inspect output: {insp.stdout.strip()!r}'
    )

try:
    k_val = int(meta['k'])
    c_val = int(meta['c'])
    ms_val = int(meta['min_spacing_parameter'])
except ValueError as exc:
    raise ValueError(
        f'Non-integer k={meta["k"]!r}, c={meta["c"]!r}, or min_spacing_parameter={meta["min_spacing_parameter"]!r} '
        f'in sylph inspect output'
    ) from exc
if k_val not in (21, 31):
    raise ValueError(f'Unsupported Sylph k-mer size k={k_val} in gtdb.syldb (expected 21 or 31)')
if c_val < 1:
    raise ValueError(f'Invalid Sylph compression parameter c={c_val} in gtdb.syldb (expected >= 1)')
if ms_val < 0:
    raise ValueError(f'Invalid min_spacing_parameter={ms_val} (expected >= 0)')
meta['k'] = k_val
meta['c'] = c_val
meta['min_spacing_parameter'] = ms_val

digest, mode = compute_file_fingerprint(syldb, full=full_checksum)
meta['syldb_size_bytes'] = syldb.stat().st_size
meta['syldb_checksum'] = f'{mode}:{digest}'
meta['syldb_checksum_mode'] = mode

Path('build/prefilter/syldb_inspect.json').write_text(
    json.dumps(meta, indent=2, sort_keys=True) + '\\n',
    encoding='utf-8',
)
PY
  """
}
