nextflow.enable.types = true

def shellQuote(value) {
  return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

process COLLECT_GTDB_HITS {
  tag "gtdb_hits"
  label 'COLLECT_GTDB_HITS'
  conda "${projectDir}/envs/build.yml"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true

  input:
  screen_files: List<Path>
  gtdb_metadata: Path?
  metadata_revision: List<String>
  strain_mode: String
  max_strains: Integer
  min_completeness: Float
  max_contamination: Float
  min_ani: Float
  min_abundance: Float
  min_samples: Integer
  max_species: Integer
  local_genome_ids: List<String>
  dedup_policy: String
  allow_empty: Boolean

  stage:
  stageAs screen_files, 'screens/*'
  stageAs gtdb_metadata, 'gtdb_metadata'

  output:
  record(
    summary: file('build/prefilter/cohort_screen_summary.tsv'),
    selected: file('build/prefilter/selected_accessions.tsv'),
    deduplicated: file('build/prefilter/deduplicated_accessions.tsv'),
    stats: file('build/prefilter/selection_stats.json')
  )

  script:
  def metaArg = gtdb_metadata ? '--gtdb_metadata gtdb_metadata' : ''
  def emptyArg = allow_empty ? '--allow_empty' : ''
  def localIdsText = local_genome_ids ? (local_genome_ids.join('\n') + '\n') : ''
  """
  set -euo pipefail
  export PYTHONPATH="${projectDir}:\${PYTHONPATH:-}"
  mkdir -p build/prefilter

  printf '%s' ${shellQuote(localIdsText)} > local_genome_ids.list

  python "${projectDir}/bin/tethys-collect-gtdb-hits.py" \
    --screens_dir screens \
    ${metaArg} \
    --strain_mode ${shellQuote(strain_mode)} \
    --max_strains_per_species ${max_strains} \
    --min_completeness ${min_completeness} \
    --max_contamination ${max_contamination} \
    --min_ani ${min_ani} \
    --min_abundance ${min_abundance} \
    --min_samples ${min_samples} \
    --max_species ${max_species} \
    --local_genome_ids local_genome_ids.list \
    --dedup_policy ${shellQuote(dedup_policy)} \
    ${emptyArg} \
    -o build/prefilter
  """
}
