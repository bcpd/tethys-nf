nextflow.enable.types = true

def shellQuote(value) {
  return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

process MERGE_ARTIFACTS {
  conda "${projectDir}/envs/tethys.yml"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true
  // Published tables can change without changing the parent directory's cache key.
  cache (params.mode != 'merge')

  input:
  tax_profiles: List<Path>
  func_profiles: List<Path>
  index_dir: Path?
  expected_samples: List<String>
  require_provenance: Boolean

  stage:
  stageAs tax_profiles, 'tax/*'
  stageAs func_profiles, 'func/*'
  stageAs index_dir, 'index'

  output:
  artifacts: Set<Path> = files("artifacts/*.nc")

  script:
  def index_arg = index_dir ? '--index_directory index' : ''
  def prov_arg = require_provenance ? '--require_provenance' : ''
  def writeExpectedCmd = (expected_samples && !expected_samples.isEmpty()) ? (
    "cat > expected_samples.txt <<'__TETHYS_EXPECTED_SAMPLES__'\n" +
    expected_samples.join('\n') + "\n__TETHYS_EXPECTED_SAMPLES__\n"
  ) : ''
  def expected_arg = (expected_samples && !expected_samples.isEmpty()) ? '--expected_samples expected_samples.txt' : ''
  """
  set -euo pipefail
  export PYTHONPATH=${shellQuote(projectDir)}:\${PYTHONPATH:-}
  mkdir -p artifacts
  ${writeExpectedCmd}python ${shellQuote("${projectDir}/bin/tethys-merge.py")} \
    --taxonomic_profiling_directory tax \
    --pathway_profiling_directory func \
    ${index_arg} \
    ${expected_arg} \
    ${prov_arg} \
    --output_directory artifacts \
    -e h5netcdf -c 4
  """
}
