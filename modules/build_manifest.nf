nextflow.enable.types = true

def shellQuote(value) {
  return value.toString().replace("'", "'\"'\"'")
}

process BUILD_MANIFEST {
  tag "manifest"
  label 'BUILD_MANIFEST'
  conda "envs/build.yml"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true

  input:
  genome_paths: List<String>
  ffn_files: List<Path>
  clusters: Path

  output:
  manifest: Path = file('build/tethys/manifest.tsv')

  script:
  if( !genome_paths || genome_paths.isEmpty() ) {
    throw new IllegalArgumentException('BUILD_MANIFEST received no genome paths')
  }
  if( !ffn_files || ffn_files.isEmpty() ) {
    throw new IllegalArgumentException('BUILD_MANIFEST received no Prodigal FFN files')
  }
  def cl = clusters
  def clusterPathEsc = shellQuote(cl.toString())
  def genomePathsText = genome_paths.collect { path -> path.toString() }.join('\n') + '\n'
  def genomePathsEsc = shellQuote(genomePathsText)
  def ffnFilesText = ffn_files.collect { path -> path.toString() }.join('\n') + '\n'
  def ffnFilesEsc = shellQuote(ffnFilesText)
  def cloud = workflow.profile.tokenize(',').contains('awsbatch')
  def publishedPrefix = shellQuote(params.outdir.replaceAll('/+$', '') + '/build/prodigal')
  def publishLocators = cloud ? """
  python - '${publishedPrefix}' <<'PY'
import csv
import sys
from pathlib import Path

with open('build/tethys/manifest.tsv', newline='') as source:
    rows = list(csv.reader(source, delimiter='\\t'))
if len(rows) != len(Path('genome_paths.list').read_text().splitlines()):
    raise ValueError('Missing staged CDS for a genome in the cloud manifest')
with open('build/tethys/manifest.tsv', 'w', newline='') as target:
    writer = csv.writer(target, delimiter='\\t')
    for row in rows:
        row[2] = f"{sys.argv[1]}/{row[0]}.ffn"
        writer.writerow(row)
PY
  """ : ''
  """
  set -euo pipefail
  mkdir -p build/tethys

  printf '%s' '${genomePathsEsc}' > genome_paths.list
  printf '%s' '${ffnFilesEsc}' > ffn_files.relative.list

  python <<'PY'
from pathlib import Path

with open('ffn_files.relative.list') as in_handle, open('ffn_files.list', 'w') as out_handle:
    for line in in_handle:
        path = line.strip()
        if path:
            out_handle.write(f"{Path(path).resolve()}\\n")
PY

  python "${projectDir}/bin/tethys-build-manifest.py" \
    --genomes_list genome_paths.list \
    --clusters '${clusterPathEsc}' \
    --prodigal_dir build/prodigal \
    --ffn_files_list ffn_files.list \
    -o build/tethys/manifest.tsv
  ${publishLocators}
  """
}
