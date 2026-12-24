nextflow.enable.types = true

def shellQuote(value) {
  return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

process INGEST_MGNIFY {
  tag "mgnify"
  label 'INGEST_MGNIFY'
  conda "${projectDir}/envs/build.yml"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true

  input:
  mgnify_dir: Path?
  mgnify_manifest: Path?
  manifest_files: List<Path>
  mgnify_metadata: Path?
  input_revision: List<String>
  require_faa: Boolean

  stage:
  stageAs mgnify_dir, 'mgnify_dir'
  stageAs mgnify_manifest, 'mgnify_manifest.raw'
  stageAs manifest_files, 'mgnify_files/*'
  stageAs mgnify_metadata, 'mgnify_meta/*'

  output:
  record(
    out_dir: file('build/mgnify'),
    annotations: file('build/mgnify/mgnify_annotations.tsv.gz'),
    gene_inventory: file('build/mgnify/gene_inventory.tsv.gz'),
    inventory: file('build/mgnify/mgnify_inventory.json'),
    provenance: file('build/mgnify/mgnify_provenance.json')
  )

  script:
  def faaArg = require_faa ? '--require_faa' : ''
  def prepManifest = mgnify_manifest ? """
  python <<'PY'
import csv
from pathlib import Path

staged = {p.name: str(p.resolve()) for p in Path('mgnify_files').iterdir() if p.is_file()}
text = Path('mgnify_manifest.raw').read_text(encoding='utf-8')
first = next((l for l in text.splitlines() if l.strip()), '')
delim = '\\t' if '\\t' in first else ','
reader = csv.DictReader(text.splitlines(), delimiter=delim)
path_cols = {'assembly', 'eggnog_tsv', 'gff', 'ffn', 'faa'}

with open('mgnify_manifest.staged.tsv', 'w', newline='', encoding='utf-8') as out:
    writer = csv.DictWriter(out, fieldnames=reader.fieldnames, delimiter='\\t')
    writer.writeheader()
    for row in reader:
        for col in path_cols:
            val = (row.get(col) or '').strip()
            if val:
                name = Path(val).name
                if name not in staged:
                    raise FileNotFoundError(f'Missing staged MGnify file for {col}: {val}')
                row[col] = staged[name]
        writer.writerow(row)
PY
  """ : ''
  def srcArg = mgnify_manifest ? '--mgnify_manifest mgnify_manifest.staged.tsv' : '--mgnify_dir mgnify_dir'
  def hasMeta = mgnify_metadata ? '1' : '0'
  """
  set -euo pipefail
  export PYTHONPATH="${projectDir}:\${PYTHONPATH:-}"
  mkdir -p build/mgnify
  ${prepManifest}

  cmd=(
    python "${projectDir}/bin/tethys-ingest-mgnify.py"
    ${srcArg}
    -o build/mgnify
  )
  if [ "${hasMeta}" = "1" ]; then
    meta_file=\$(find mgnify_meta -maxdepth 1 \\( -type f -o -type l \\) | head -n 1)
    if [ -z "\$meta_file" ]; then
      echo "[INGEST_MGNIFY] Expected staged mgnify_metadata file under mgnify_meta/" >&2
      exit 1
    fi
    cmd+=(--mgnify_metadata "\$meta_file")
  fi
  if [ -n "${faaArg}" ]; then
    cmd+=(${faaArg})
  fi
  "\${cmd[@]}"
  """
}
