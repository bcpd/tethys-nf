nextflow.enable.types = true

process TETHYS_INDEX {
  tag "index"
  label 'TETHYS_INDEX'
  conda "envs/tethys.yml"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true

  input:
  preprocess_dir: Path
  assemblies: List<Path>
  pathway_db: Path?

  stage:
  stageAs assemblies, 'genomes/*'
  stageAs pathway_db, 'pathway/pathway_input'

  output:
  index: Path = file('build/tethys/index')

  script:
  def profiles = workflow.profile.tokenize(',')
  def cloud = profiles.contains('awsbatch')
  def useStagedGenomes = cloud || profiles.contains('docker') || params.mgnify_dir != null || params.mgnify_manifest != null || params.mgnify_catalogues != null || params.gtdb_syldb != null
  def genomeList = "${preprocess_dir}/genomes.tsv.gz"
  def indexGenomes = useStagedGenomes ? 'staged-genomes.tsv' : genomeList
  def packagedPathway = !cloud && params.pathway_db?.toString()?.trim()?.toLowerCase() == 'packaged'
  def shaArg = (!cloud && params.pathway_db_sha256 != null) ? "--pathway_database_sha256 '${params.pathway_db_sha256.toString().trim()}'" : ''
  def pathwayArg = packagedPathway ? "--pathway_database packaged ${shaArg}".trim() : (pathway_db ? "--pathway_database \"pathway/pathway_input\" ${shaArg}".trim() : '')
  def rewriteStagedGenomes = useStagedGenomes ? """
    python - "${genomeList}" <<'PY'
import csv
import gzip
import sys
from pathlib import Path

with gzip.open(sys.argv[1], 'rt', newline='') as source, open('staged-genomes.tsv', 'w', newline='') as target:
    writer = csv.writer(target, delimiter='\\t', lineterminator='\\n')
    for genome, locator in csv.reader(source, delimiter='\\t'):
        staged = Path('genomes') / Path(locator).name
        if staged.stem != genome or not staged.is_file():
            raise ValueError(f'Missing staged assembly for {genome}: {locator}')
        writer.writerow([genome, staged])
PY
  """ : ''
  def prepareCloudPathway = ''
  if( cloud ) {
    def expected = env('TETHYS_PATHWAY_DB_SHA256') ?: ''
    if( !(expected ==~ /[0-9a-fA-F]{64}/) ) {
      throw new IllegalArgumentException('TETHYS_PATHWAY_DB_SHA256 must identify the frozen pathway database')
    }
    prepareCloudPathway = """
    python <<'PY'
from pathlib import Path
from importlib.resources import files

pathway = ${pathway_db ? "Path('pathway/pathway_input')" : "files('kegg_pathway_profiler').joinpath('data/database.pkl.gz')"}
if not pathway.is_file():
    raise FileNotFoundError('Missing frozen pathway database; supply --pathway_db')
Path('pathway-source').symlink_to(Path(pathway).resolve())
PY
    printf '%s  pathway-source\\n' '${expected}' | sha256sum -c -
    """
    pathwayArg = '--pathway_database "pathway-source"'
  }
  """
  set -eu
  export PYTHONPATH="${projectDir}:\${PYTHONPATH:-}"
  mkdir -p build/tethys
  ${rewriteStagedGenomes}
  ${prepareCloudPathway}
  if [ -f "${preprocess_dir}/annotation_metadata.json" ]; then
    python "${projectDir}/bin/tethys-index.py" \
      -f "${preprocess_dir}/cds.fasta.gz" \
      -m "${preprocess_dir}/feature_mapping.tsv.gz" \
      -g "${indexGenomes}" \
      -d build/tethys/index \
      -p ${task.cpus} \
      ${pathwayArg} \
      --annotation_metadata "${preprocess_dir}/annotation_metadata.json"
  else
    python "${projectDir}/bin/tethys-index.py" \
      -f "${preprocess_dir}/cds.fasta.gz" \
      -m "${preprocess_dir}/feature_mapping.tsv.gz" \
      -g "${indexGenomes}" \
      -d build/tethys/index \
      -p ${task.cpus} \
      ${pathwayArg}
  fi
  """
}
