nextflow.enable.types = true

def shellQuote(value) {
  return "'" + value.toString().replace("'", "'\"'\"'") + "'"
}

process EGGNOG_MAPPER {
  tag { faa.baseName }
  label 'EGGNOG_MAPPER'
  conda "${projectDir}/envs/eggnog.yml"
  publishDir "${params.outdir}", mode: 'copy', overwrite: true

  input:
  faa: Path
  eggnog_db: Path
  db_metadata: Path
  eggnog_mode: String
  eggnog_dbmem: Boolean
  eggnog_extra_args: String

  stage:
  stageAs eggnog_db, 'eggnog_db'

  output:
  annotations: Path = file("build/eggnog/${faa.baseName}.emapper.annotations")

  script:
  def sampleId = faa.baseName
  def dbmemFlag = eggnog_dbmem ? 'True' : 'False'
  """
  set -euo pipefail
  export PYTHONPATH="${projectDir}:\${PYTHONPATH:-}"
  mkdir -p build/eggnog

  python - ${shellQuote(faa)} ${shellQuote(sampleId)} ${shellQuote(eggnog_mode)} ${shellQuote(dbmemFlag)} ${shellQuote(eggnog_extra_args ?: '')} ${task.cpus} <<'PY'
import shutil
import subprocess
import sys
from pathlib import Path
from tethys.annotations import iter_fasta_records, normalize_protein_sequence, validate_eggnog_extra_args

faa_path = Path(sys.argv[1])
sample_id = sys.argv[2]
mode = sys.argv[3]
use_dbmem = sys.argv[4] == 'True'
extra_raw = sys.argv[5]
cpus = int(sys.argv[6])

out_dir = Path('build/eggnog')
out_file = out_dir / f'{sample_id}.emapper.annotations'
db_dir = Path('eggnog_db')

extra_tokens = validate_eggnog_extra_args(extra_raw)

# Empty protein FASTA -> emit valid zero-hit header cleanly without invoking emapper.py
records = []
seen_ids = set()
if faa_path.stat().st_size > 0:
    for gene_id, seq in iter_fasta_records(faa_path):
        if gene_id in seen_ids:
            raise ValueError(f'Duplicate protein ID {gene_id!r} in {faa_path}')
        seen_ids.add(gene_id)
        records.append((gene_id, normalize_protein_sequence(seq)))

if not records:
    out_file.write_text('## emapper-empty-input\\n#query\\tseed_ortholog\\tKEGG_ko\\n', encoding='utf-8')
    sys.exit(0)

# Write stop-normalized task-local FAA so unclustered and clustered runs feed identical sequences to emapper.py
norm_faa = Path(f'{sample_id}.normalized.faa')
with norm_faa.open('w', encoding='utf-8') as fh:
    for gene_id, norm_seq in records:
        fh.write(f'>{gene_id}\\n{norm_seq}\\n')

emapper_exe = shutil.which('emapper.py')
if emapper_exe is None and (db_dir / '.stub').is_file():
    lines = ['## emapper-stub', '#query\\tseed_ortholog\\tKEGG_ko']
    for gene_id, _ in records:
        lines.append(f'{gene_id}\\tstub\\tko:K00001')
    out_file.write_text('\\n'.join(lines) + '\\n', encoding='utf-8')
    sys.exit(0)

if emapper_exe is None:
    raise FileNotFoundError('emapper.py executable not found on PATH')

cmd = [
    emapper_exe,
    '-i', str(norm_faa),
    '-o', sample_id,
    '--output_dir', str(out_dir),
    '--data_dir', str(db_dir),
    '-m', mode,
    '--cpu', str(cpus),
    '--override',
]
if use_dbmem:
    cmd.append('--dbmem')
cmd.extend(extra_tokens)

subprocess.run(cmd, check=True)
if not out_file.is_file():
    raise FileNotFoundError(f'emapper.py completed without creating expected output: {out_file}')
PY
  """
}
