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
  annotation_metadata: Path?

  stage:
  stageAs ffn_files, 'cds/*'

  output:
  preprocess: Path = file('build/tethys/preprocess')

  script:
  def cloud = workflow.profile.tokenize(',').contains('awsbatch')
  def annFormat = annotation_metadata ? 'custom' : 'pykofamsearch'
  def metaArg = annotation_metadata ? "--annotation_metadata \"${annotation_metadata}\"" : ''
  def strictArg = (annotation_metadata && (params.annotation_backend == 'eggnog' || params.cluster_proteins || params.mgnify_dir != null || params.mgnify_manifest != null || params.mgnify_catalogues != null || params.gtdb_syldb != null)) ? '--strict_annotations' : ''
  def allCdsArg = (!cloud && params.index_all_cds) ? '--index_all_cds' : ''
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
    --annotation_format ${annFormat} \
    ${metaArg} \
    ${strictArg} \
    ${allCdsArg}
  """
}
