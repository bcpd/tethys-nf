nextflow.enable.types = true

def shellQuote(value) {
  return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

process FETCH_GTDB_GENOMES {
  tag "gtdb_fetch"
  label 'FETCH_GTDB_GENOMES'
  conda "${projectDir}/envs/build.yml"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true

  input:
  selected_accessions: Path
  selection_stats: Path
  inspect_json: Path
  gtdb_genomes_dir: Path?
  mirror_revision: List<String>
  cache_dir: String?
  cache_revision: List<String>
  fetch_source: String
  mirror_url: String?
  checksum_manifest: Path?
  min_kmers: Integer
  min_count_correct: Integer
  sylph_options: String
  fail_on_missing: Boolean
  allow_empty: Boolean

  stage:
  stageAs gtdb_genomes_dir, 'gtdb_mirror'
  stageAs checksum_manifest, 'gtdb_checksums.tsv'

  output:
  record(
    genomes_dir: file('build/prefilter/genomes'),
    inventory: file('build/prefilter/fetched_inventory.json'),
    metadata: file('build/prefilter/prefilter_metadata.json'),
    missing: file('build/prefilter/missing_accessions.tsv')
  )

  script:
  def mirrorDirArg = gtdb_genomes_dir ? '--gtdb_genomes_dir gtdb_mirror' : ''
  def cacheArg = cache_dir ? "--cache_dir ${shellQuote(cache_dir)}" : ''
  def mirrorUrlArg = mirror_url ? "--mirror_url ${shellQuote(mirror_url)}" : ''
  def csArg = checksum_manifest ? '--checksum_manifest gtdb_checksums.tsv' : ''
  def noFailArg = fail_on_missing ? '' : '--no_fail_on_missing'
  def emptyArg = allow_empty ? '--allow_empty' : ''
  """
  set -euo pipefail
  export PYTHONPATH="${projectDir}:\${PYTHONPATH:-}"
  mkdir -p build/prefilter/genomes

  python "${projectDir}/bin/tethys-fetch-gtdb-genomes.py" \
    --selected_accessions ${shellQuote(selected_accessions)} \
    --selection_stats ${shellQuote(selection_stats)} \
    --inspect_json ${shellQuote(inspect_json)} \
    ${mirrorDirArg} \
    ${cacheArg} \
    --fetch_source ${shellQuote(fetch_source)} \
    ${mirrorUrlArg} \
    ${csArg} \
    --min_kmers ${min_kmers} \
    --min_count_correct ${min_count_correct} \
    --sylph_options=${shellQuote(sylph_options ?: '')} \
    ${noFailArg} \
    ${emptyArg} \
    -o build/prefilter
  """
}
