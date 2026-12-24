nextflow.enable.types = true

def shellQuote(value) {
  return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

process MERGE_ANNOTATIONS {
  tag { backend }
  label 'MERGE_ANNOTATIONS'
  conda "${projectDir}/envs/build.yml"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true

  input:
  annotation_files: List<Path>
  backend: String
  faa_files: List<Path>
  gene_inventory: Path?
  protein_clusters: Path?
  chunk_reps: Path?
  cluster_stats: Path?
  db_metadata: Path?
  kofam_dir: String?
  kofam_db_path: Path?
  kofam_revision: List<String>
  full_db_checksum: Boolean
  mgnify_annotations: Path?
  mgnify_gene_inventory: Path?
  mgnify_provenance: Path?
  prefilter_metadata: Path?
  allow_mixed_annotations: Boolean

  stage:
  stageAs annotation_files, 'ann/*'
  stageAs faa_files, 'faa/*'
  stageAs gene_inventory, 'denovo_gene_inventory.tsv.gz'
  stageAs protein_clusters, 'protein_clusters.tsv.gz'
  stageAs chunk_reps, 'chunk_reps.tsv'
  stageAs cluster_stats, 'cluster_stats.json'
  stageAs db_metadata, 'db_metadata.json'
  stageAs kofam_db_path, 'kofam_db'
  stageAs mgnify_annotations, 'mgnify_annotations.tsv.gz'
  stageAs mgnify_gene_inventory, 'mgnify_gene_inventory.tsv.gz'
  stageAs mgnify_provenance, 'mgnify_provenance.json'
  stageAs prefilter_metadata, 'prefilter_metadata.json'

  output:
  record(
    annotations: file('build/tethys/annotations.tsv.gz'),
    metadata: file('build/tethys/annotation_metadata.json'),
    sources: file('build/tethys/genome_annotation_sources.tsv')
  )

  script:
  def invArg = gene_inventory ? "--gene_inventory denovo_gene_inventory.tsv.gz" : ''
  def cluArg = protein_clusters ? "--protein_clusters protein_clusters.tsv.gz" : ''
  def chunkRepsArg = chunk_reps ? "--chunk_reps chunk_reps.tsv" : ''
  def statsArg = cluster_stats ? "--cluster_stats cluster_stats.json" : ''
  def dbMetaArg = db_metadata ? "--db_metadata db_metadata.json" : ''
  def effectiveKofamDir = kofam_db_path ? 'kofam_db' : (kofam_dir ?: '')
  def kofamArg = effectiveKofamDir ? "--kofam_dir ${shellQuote(effectiveKofamDir)}" : ''
  def fullArg = full_db_checksum ? '--full_db_checksum' : ''
  def mgAnnArg = mgnify_annotations ? "--mgnify_annotations mgnify_annotations.tsv.gz" : ''
  def mgInvArg = mgnify_gene_inventory ? "--mgnify_gene_inventory mgnify_gene_inventory.tsv.gz" : ''
  def mgProvArg = mgnify_provenance ? "--mgnify_provenance mgnify_provenance.json" : ''
  def preArg = prefilter_metadata ? "--prefilter_metadata prefilter_metadata.json" : ''
  def mixedArg = allow_mixed_annotations ? '--allow_mixed_annotations' : ''
  def eggModeArg = (backend == 'eggnog') ? "--eggnog_mode=${shellQuote(params.eggnog_mode ?: 'diamond')}" : ''
  def eggExtraArg = (backend == 'eggnog') ? "--eggnog_extra_args=${shellQuote(params.eggnog_extra_args ?: '')}" : ''
  """
  set -euo pipefail
  export PYTHONPATH="${projectDir}:\${PYTHONPATH:-}"
  mkdir -p build/tethys

  tool_ver=""
  if [ "${backend}" = "pykofamsearch" ] && command -v pykofamsearch >/dev/null 2>&1; then
    tool_ver=\$(pykofamsearch --version 2>&1 | head -n 1 | tr -d '\\r' || true)
  elif [ "${backend}" = "kofamscan" ] && command -v exec_annotation >/dev/null 2>&1; then
    tool_ver=\$(exec_annotation --version 2>&1 | head -n 1 | tr -d '\\r' || true)
  fi

  : > ann.list
  if [ -d ann ]; then
    find ann -maxdepth 1 \\( -type f -o -type l \\) | LC_ALL=C sort > ann.list
  fi

  : > faa.list
  if [ -z "${gene_inventory ?: ''}" ] && [ -d faa ]; then
    find faa -maxdepth 1 \\( -type f -o -type l \\) | LC_ALL=C sort > faa.list
  fi

  cmd=(
    python "${projectDir}/bin/tethys-merge-annotations.py"
    --backend ${shellQuote(backend)}
    --out_annotations build/tethys/annotations.tsv.gz
    --out_metadata build/tethys/annotation_metadata.json
    --out_sources build/tethys/genome_annotation_sources.tsv
  )
  if [ -s ann.list ]; then
    cmd+=(--annotations_list ann.list)
  fi
  if [ -s faa.list ]; then
    cmd+=(--faa_list faa.list)
  fi
  if [ -s ann.list ] || [ -s faa.list ] || [ -n "${gene_inventory ?: ''}" ]; then
    cmd+=(--strict_report_ownership)
  fi
  if [ -n "\$tool_ver" ]; then
    cmd+=(--tool_version "\$tool_ver")
  fi

  "\${cmd[@]}" \
    ${invArg} \
    ${cluArg} \
    ${chunkRepsArg} \
    ${statsArg} \
    ${dbMetaArg} \
    ${kofamArg} \
    ${fullArg} \
    ${mgAnnArg} \
    ${mgInvArg} \
    ${mgProvArg} \
    ${preArg} \
    ${mixedArg} \
    ${eggModeArg} \
    ${eggExtraArg}
  """
}
