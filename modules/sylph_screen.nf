nextflow.enable.types = true

def shellQuote(value) {
  return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

process SYLPH_SCREEN {
  tag { sample_id }
  label 'SYLPH_SCREEN'
  conda "${projectDir}/envs/tethys.yml"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true

  input:
  record(
    sample_id: String,
    fastq_1: Path,
    fastq_2: Path
  )
  gtdb_syldb: Path
  syldb_inspect: Path
  min_ani: Float
  min_kmers: Integer
  min_count_correct: Integer
  sylph_options: String

  stage:
  stageAs fastq_1, 'reads_1.fastq.gz'
  stageAs fastq_2, 'reads_2.fastq.gz'
  stageAs gtdb_syldb, 'gtdb.syldb'
  stageAs syldb_inspect, 'syldb_inspect.json'

  output:
  record(
    sample_id: sample_id,
    screen: file("build/prefilter/screens/${sample_id}.sylph.tsv")
  )

  script:
  """
  set -euo pipefail
  mkdir -p build/prefilter/screens

  python - ${shellQuote(sample_id)} ${min_ani} ${min_kmers} ${min_count_correct} ${shellQuote(sylph_options ?: '')} ${task.cpus} <<'PY'
import json
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

sample_id = sys.argv[1]
min_ani = sys.argv[2]
min_kmers = sys.argv[3]
min_count_correct = sys.argv[4]
extra_raw = sys.argv[5]
cpus = sys.argv[6]

inspect_meta = json.loads(Path('syldb_inspect.json').read_text(encoding='utf-8'))
k_val = inspect_meta.get('k')
c_val = inspect_meta.get('c')
ms_val = inspect_meta.get('min_spacing_parameter')
if (
    not isinstance(k_val, int) or k_val not in (21, 31)
    or not isinstance(c_val, int) or c_val < 1
    or not isinstance(ms_val, int) or ms_val < 0
):
    raise ValueError(
        f'Incompatible syldb_inspect.json parameters: k={k_val!r}, c={c_val!r}, min_spacing_parameter={ms_val!r}'
    )

# Strict allowlist aligned to Sylph 0.7.0 `sylph profile` CLI (prevents invalid flags & managed overrides)
ALLOWED_BOOL_FLAGS = {'--estimate-unknown', '-u', '--no-ci', '--log-reassignments'}
ALLOWED_VALUE_FLAGS = {'--read-seq-id', '-c'}
extra_tokens = shlex.split(extra_raw) if extra_raw.strip() else []
validated_tokens = []
requested_c = None
idx = 0
while idx < len(extra_tokens):
    tok = extra_tokens[idx]
    if not tok.startswith('-'):
        raise ValueError(f'Unexpected positional argument in --prefilter_sylph_options: {tok!r}')
    if '=' in tok:
        flag, val = tok.split('=', 1)
        if flag not in ALLOWED_VALUE_FLAGS:
            raise ValueError(f'Disallowed flag in --prefilter_sylph_options: {flag!r}')
        if not val:
            raise ValueError(f'Missing value for flag {flag!r} in --prefilter_sylph_options')
        idx += 1
    elif tok in ALLOWED_BOOL_FLAGS:
        validated_tokens.append(tok)
        idx += 1
        continue
    elif tok in ALLOWED_VALUE_FLAGS:
        if idx + 1 >= len(extra_tokens) or extra_tokens[idx + 1].startswith('-'):
            raise ValueError(f'Missing value for flag {tok!r} in --prefilter_sylph_options')
        flag, val = tok, extra_tokens[idx + 1]
        idx += 2
    else:
        raise ValueError(f'Disallowed flag in --prefilter_sylph_options: {tok!r}')

    if flag == '-c':
        try:
            c_req = int(val)
        except ValueError as exc:
            raise ValueError(f'Non-integer -c value in --prefilter_sylph_options: {val!r}') from exc
        if c_req < 1 or c_req > c_val:
            raise ValueError(
                f'Incompatible read subsampling -c {c_req}: must be in [1, {c_val}] to match gtdb.syldb (c={c_val})'
            )
        requested_c = c_req
    elif flag == '--read-seq-id':
        try:
            seq_id = float(val)
        except ValueError as exc:
            raise ValueError(f'Non-numeric --read-seq-id value: {val!r}') from exc
        if not (0.0 < seq_id <= 100.0):
            raise ValueError(f'Out-of-range --read-seq-id value: {seq_id} (expected (0, 100])')
        validated_tokens.extend([flag, val])

# Always pass compatible -k and -c matching the inspected gtdb.syldb (Sylph 0.7.0 requires read_k == db_k and read_c <= db_c)
effective_c = requested_c if requested_c is not None else c_val

sylph = shutil.which('sylph')
if not sylph:
    raise FileNotFoundError('sylph executable not found on PATH')

cmd = [
    sylph, 'profile',
    '-t', cpus,
    '-k', str(k_val),
    '-c', str(effective_c),
    '--minimum-ani', min_ani,
    '--min-number-kmers', min_kmers,
    '--min-count-correct', min_count_correct,
    *validated_tokens,
    'gtdb.syldb',
    '-1', 'reads_1.fastq.gz',
    '-2', 'reads_2.fastq.gz',
]
res = subprocess.run(cmd, capture_output=True, text=True, check=True)
lines = [l for l in res.stdout.splitlines() if l.strip()]
if not lines:
    raise ValueError(f'sylph profile produced empty output for sample {sample_id!r}')
header = set(lines[0].split('\\t'))
required_cols = {'Genome_file', 'Taxonomic_abundance', 'Adjusted_ANI'}
if not required_cols.issubset(header):
    raise ValueError(
        f'sylph profile output for sample {sample_id!r} missing required columns {sorted(required_cols - header)}'
    )
Path(f'build/prefilter/screens/{sample_id}.sylph.tsv').write_text(res.stdout, encoding='utf-8')
PY
  """
}
