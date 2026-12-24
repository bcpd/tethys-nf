nextflow.enable.types = true

def shellQuote(value) {
  return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

process RECORD_KOFAM_META {
  tag "kofam_meta"
  label 'RECORD_KOFAM_META'
  conda "${projectDir}/envs/build.yml"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true

  input:
  kofam_dir: String
  kofam_db_path: Path?
  backend: String
  full_db_checksum: Boolean
  kofam_revision: List<String>
  prefilter_metadata: Path?

  stage:
  stageAs kofam_db_path, 'kofam_db'
  stageAs prefilter_metadata, 'prefilter_metadata.json'

  output:
  metadata: Path = file('build/tethys/annotation_metadata.json')

  script:
  def fullFlag = full_db_checksum ? 'True' : 'False'
  def effectiveDir = kofam_db_path ? 'kofam_db' : kofam_dir
  def prefilterArg = prefilter_metadata ? 'prefilter_metadata.json' : ''
  """
  set -euo pipefail
  mkdir -p build/tethys

  tool_ver="unknown"
  if [ "${backend}" = "pykofamsearch" ] && command -v pykofamsearch >/dev/null 2>&1; then
    tool_ver=\$(pykofamsearch --version 2>&1 | head -n 1 | tr -d '\\r' || echo "unknown")
  elif command -v exec_annotation >/dev/null 2>&1; then
    tool_ver=\$(exec_annotation --version 2>&1 | head -n 1 | tr -d '\\r' || echo "unknown")
  fi

  python - ${shellQuote(effectiveDir)} ${shellQuote(backend)} ${shellQuote(fullFlag)} "\$tool_ver" ${shellQuote(prefilterArg)} <<'PY'
import hashlib
import json
import sys
from pathlib import Path

root = Path(sys.argv[1])
backend = sys.argv[2]
full_checksum = sys.argv[3] == 'True'
tool_ver = sys.argv[4] or 'unknown'
prefilter_path = sys.argv[5]

def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b''):
            h.update(chunk)
    return h.hexdigest()

if (root / '.stub').is_file():
    db_meta = {
        'backend': backend,
        'tool_version': 'stub',
        'db_version': 'stub',
        'db_checksum': 'stub',
        'db_checksum_mode': 'stub',
    }
else:
    ko_list = root / 'ko_list'
    profiles_dir = root / 'profiles'
    ko_digest = sha256_file(ko_list)
    with ko_list.open('r', encoding='utf-8', errors='replace') as fh:
        ko_rows = sum(1 for i, l in enumerate(fh) if i > 0 and l.strip())
    hmm_files = sorted(
        (p for p in profiles_dir.rglob('*.hmm') if p.is_file()),
        key=lambda p: p.relative_to(root).as_posix(),
    )
    total_hmm_bytes = sum(p.stat().st_size for p in hmm_files)
    use_full_hmms = full_checksum or total_hmm_bytes <= (64 * 1024 * 1024)
    combined = hashlib.sha256()
    combined.update(f'ko_list\\t{ko_list.stat().st_size}\\tsha256\\t{ko_digest}\\n'.encode('utf-8'))
    if use_full_hmms:
        for p in hmm_files:
            rel = p.relative_to(root).as_posix()
            combined.update(f'{rel}\\t{p.stat().st_size}\\tsha256\\t{sha256_file(p)}\\n'.encode('utf-8'))
    else:
        n = len(hmm_files)
        step = max(1, n // 64)
        sample_idx = set(range(0, n, step)) | {0, n // 2, n - 1}
        for idx, p in enumerate(hmm_files):
            rel = p.relative_to(root).as_posix()
            sz = p.stat().st_size
            if idx in sample_idx:
                combined.update(f'{rel}\\t{sz}\\tsha256-sample\\t{sha256_file(p)}\\n'.encode('utf-8'))
            else:
                combined.update(f'{rel}\\t{sz}\\n'.encode('utf-8'))

    checksum_mode = 'sha256' if use_full_hmms else 'sha256-fast-v1'
    db_meta = {
        'backend': backend,
        'tool_version': tool_ver,
        'db_version': f'ko_list:{ko_rows}-hmms:{len(hmm_files)}-{ko_digest[:12]}',
        'db_checksum': f'{checksum_mode}:{combined.hexdigest()}',
        'db_checksum_mode': checksum_mode,
    }

payload = {
    'annotation_backend': backend,
    'annotation_provenance': {
        'backend': backend,
        'tool_version': db_meta['tool_version'],
        'db_version': db_meta['db_version'],
        'db_checksum': db_meta['db_checksum'],
        'db_checksum_mode': db_meta['db_checksum_mode'],
        'sources': [
            {
                'type': 'de_novo',
                'backend': backend,
                'tool_version': db_meta['tool_version'],
                'db_version': db_meta['db_version'],
                'db_checksum': db_meta['db_checksum'],
            }
        ],
        'mixed_annotations_override': False,
        'protein_clustering': {'enabled': False},
    },
}
if prefilter_path:
    payload['gtdb_prefilter'] = json.loads(Path(prefilter_path).read_text(encoding='utf-8'))
Path('build/tethys/annotation_metadata.json').write_text(
    json.dumps(payload, indent=2, sort_keys=True) + '\\n',
    encoding='utf-8',
)
PY
  """
}
