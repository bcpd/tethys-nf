nextflow.enable.types = true

def shellQuote(value) {
  return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

process FETCH_MGNIFY_CATALOGUES {
  tag "mgnify_fetch"
  label 'FETCH_MGNIFY_CATALOGUES'
  conda "${projectDir}/envs/build.yml"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true, pattern: 'build/mgnify_fetch/{fetch_manifest.json,mgnify_metadata.tsv}'

  input:
  catalogues: String
  cache_dir: String
  include_faa: Boolean
  base_url: String

  output:
  record(
    catalogues_dir: file('build/mgnify_fetch/catalogues'),
    metadata: file('build/mgnify_fetch/mgnify_metadata.tsv'),
    fetch_manifest: file('build/mgnify_fetch/fetch_manifest.json')
  )

  script:
  def faaArg = include_faa ? '--include_faa' : ''
  """
  set -euo pipefail
  export PYTHONPATH="${projectDir}:\${PYTHONPATH:-}"
  mkdir -p build/mgnify_fetch

  python "${projectDir}/bin/tethys-fetch-mgnify.py" \
    --catalogues ${shellQuote(catalogues)} \
    --cache_dir ${shellQuote(cache_dir)} \
    --base_url ${shellQuote(base_url)} \
    --threads ${task.cpus} \
    ${faaArg} \
    -o build/mgnify_fetch
  """
}
