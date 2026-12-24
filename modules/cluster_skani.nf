nextflow.enable.types = true

process CLUSTER_SKANI {
  tag "skani"
  label 'CLUSTER_SKANI'
  conda "envs/build.yml"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true

  input:
  fasta: List<Path>

  output:
  record(
    clusters: file('build/clusters/genome_clusters.tsv'),
    representatives: file('build/clusters/representatives.tsv')
  )

  script:
  if( !fasta || fasta.isEmpty() ) {
    throw new IllegalArgumentException('CLUSTER_SKANI received no FASTA files')
  }
  def outdir = 'build/clusters'
  def flist = "genomes.list"
  def ids   = "genome_ids.tsv"
  def min_af = 15
  def s = 80
  def c = 125
  def m = 1000
  def t = task.cpus
  def prefix = 'PSLC-'
  """
  set -euo pipefail
  mkdir -p ${outdir}

  python <<'PY'
import os
from pathlib import Path

inputs = []
for entry in Path('.').iterdir():
    if entry.is_file() and entry.suffix.lower() in {'.fna', '.fa', '.fasta'}:
        inputs.append((entry.name, os.path.abspath(entry)))

inputs.sort(key=lambda item: item[0])
if not inputs:
    raise ValueError('CLUSTER_SKANI found no staged FASTA files')

with open('${flist}', 'w', encoding='utf-8') as fh:
    for name, _ in inputs:
        fh.write(f"{name}\\n")

with open('${ids}', 'w', encoding='utf-8') as fh:
    for name, abs_path in inputs:
        fh.write(f"{name}\\t{abs_path}\\n")
PY

  genome_count=\$(wc -l < "${flist}" | tr -d '[:space:]')
  if [ "\$genome_count" -le 1 ]; then
    printf "Ref_file\\tQuery_file\\tANI\\tAlign_fraction_ref\\tAlign_fraction_query\\n" > skani_output.tsv
  else
    skani triangle --sparse -t ${t} -o skani_output.tsv -l ${flist} \
      --min-af ${min_af} -s ${s} -c ${c} -m ${m} --ci
    test -f skani_output.tsv
  fi

  if [ -s skani_output.tsv ]; then
    python - skani_output.tsv <<'PY'
import sys
with open(sys.argv[1], 'r', encoding='utf-8') as fh:
    header = fh.readline().rstrip('\\r\\n').split('\\t')
if len(header) < 5 or header[:5] not in (
    ['Ref_file', 'Query_file', 'ANI', 'Align_fraction_ref', 'Align_fraction_query'],
    ['q', 'r', 'ani', 'af_q', 'af_r'],
):
    raise ValueError(f'Unexpected skani_output.tsv header (expected 5 columns): {header[:5]!r}')
PY
  fi

  python "${projectDir}/bin/edgelist_to_clusters.py" --basename -t 95 -a 50 --af_mode relaxed \
      --cluster_prefix ${prefix} \
      -o ${outdir}/genome_clusters.tsv \
      --identifiers ${ids} \
      --export_graph ${outdir}/networkx_graph.pkl \
      --export_dict  ${outdir}/dict.pkl \
      --export_representatives ${outdir}/representatives.tsv < <(cut -f1-5 skani_output.tsv | tail -n +2)
  """
}
