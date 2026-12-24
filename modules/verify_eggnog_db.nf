nextflow.enable.types = true

process VERIFY_EGGNOG_DB {
  tag "eggnog_db"
  label 'VERIFY_EGGNOG_DB'
  conda "${projectDir}/envs/eggnog.yml"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true

  input:
  eggnog_db: Path
  eggnog_mode: String
  full_db_checksum: Boolean
  db_revision: List<String>

  stage:
  stageAs eggnog_db, 'eggnog_db'

  output:
  db_metadata: Path = file('build/eggnog/db_metadata.json')

  script:
  def fullFlag = full_db_checksum ? 'True' : 'False'
  """
  set -euo pipefail
  export PYTHONPATH="${projectDir}:\${PYTHONPATH:-}"
  mkdir -p build/eggnog

  tool_ver="unknown"
  if command -v emapper.py >/dev/null 2>&1; then
    tool_ver=\$(emapper.py --version 2>&1 | head -n 1 | tr -d '\\r' || echo "unknown")
  fi

  python - "${eggnog_mode}" "${fullFlag}" "\$tool_ver" <<'PY'
import json
import sys
from pathlib import Path
from tethys.annotations import compute_db_provenance

mode = sys.argv[1]
full_checksum = sys.argv[2] == 'True'
tool_ver = sys.argv[3] or 'unknown'

meta = compute_db_provenance(
    Path('eggnog_db'),
    backend='eggnog',
    mode=mode,
    full_checksum=full_checksum,
    tool_version=tool_ver,
)
Path('build/eggnog/db_metadata.json').write_text(
    json.dumps(meta, indent=2, sort_keys=True) + '\\n',
    encoding='utf-8',
)
PY
  """
}
