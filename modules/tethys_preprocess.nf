nextflow.enable.types = true

process TETHYS_PREPROCESS {
  tag "preprocess"
  label 'TETHYS_PREPROCESS'
  conda "envs/tethys.yml"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true

  input:
  manifest: Path
  annotations: Path
  ffn_files: List<Path>

  stage:
  stageAs ffn_files, 'cds/*'

  output:
  preprocess: Path = file('build/tethys/preprocess')

  script:
  """
  set -eu
  export PYTHONPATH="${projectDir}:\${PYTHONPATH:-}"
  mkdir -p build/tethys/preprocess
  python - "${manifest}" <<'PY'
import csv
import sys
from pathlib import Path

staged = {}
for path in Path('cds').iterdir():
    if not path.is_file() or path.suffix != '.ffn' or path.stem in staged:
        raise ValueError(f'Invalid or ambiguous staged CDS: {path}')
    staged[path.stem] = path

with open(sys.argv[1], newline='') as source, open('staged-manifest.tsv', 'w', newline='') as target:
    writer = csv.writer(target, delimiter='\\t')
    for row in csv.reader(source, delimiter='\\t'):
        if row[0] not in staged:
            raise ValueError(f'Missing staged CDS for genome {row[0]}')
        row[2] = str(staged.pop(row[0]))
        writer.writerow(row)
PY
  python "${projectDir}/bin/tethys-preprocess.py" \
    -i staged-manifest.tsv \
    -a "${annotations}" \
    -o build/tethys/preprocess \
    --annotation_format pykofamsearch
  """
}
