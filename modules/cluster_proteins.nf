nextflow.enable.types = true

process CLUSTER_PROTEINS {
  tag { mode }
  label 'CLUSTER_PROTEINS'
  conda { params.protein_clustering_mode == 'exact' ? "${projectDir}/envs/build.yml" : "${projectDir}/envs/eggnog.yml" }
  publishDir "${params.outdir}", mode: 'copy', overwrite: true

  input:
  faa_files: List<Path>
  mode: String
  min_seq_id: Float
  cov: Float
  cov_mode: Integer
  chunk_size: Integer

  stage:
  stageAs faa_files, 'faa/*'

  output:
  record(
    chunks_dir: file('build/protein_clusters/chunks'),
    representatives: file('build/protein_clusters/representatives.faa'),
    clusters: file('build/protein_clusters/protein_clusters.tsv.gz'),
    gene_inventory: file('build/protein_clusters/gene_inventory.tsv.gz'),
    chunk_reps: file('build/protein_clusters/chunk_reps.tsv'),
    stats: file('build/protein_clusters/cluster_stats.json')
  )

  script:
  if( !faa_files || faa_files.isEmpty() ) {
    throw new IllegalArgumentException('CLUSTER_PROTEINS received no FAA files')
  }
  """
  set -euo pipefail
  export PYTHONPATH="${projectDir}:\${PYTHONPATH:-}"
  mkdir -p build/protein_clusters

  python "${projectDir}/bin/tethys-cluster-proteins.py" \
    --faa_dir faa \
    --mode "${mode}" \
    --min_seq_id ${min_seq_id} \
    --cov ${cov} \
    --cov_mode ${cov_mode} \
    --threads ${task.cpus} \
    --chunk_size ${chunk_size} \
    -o build/protein_clusters
  """
}
