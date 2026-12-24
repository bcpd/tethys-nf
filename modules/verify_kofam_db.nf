nextflow.enable.types = true

def shellQuote(value) {
  return value.toString().replace("'", "'\"'\"'")
}

process VERIFY_KOFAM_DB {
  tag "kofam_db"
  label 'VERIFY_KOFAM_DB'
  conda "envs/build.yml"

  input:
  kofam_param: String?
  profiles_archive: Path?
  ko_list: Path?

  output:
  db_dir: String = task.ext.verified_dir

  script:
  if( profiles_archive && ko_list ) {
    def profilesHash = env('TETHYS_KOFAM_PROFILES_SHA256') ?: ''
    def listHash = env('TETHYS_KOFAM_KO_LIST_SHA256') ?: ''
    if( !([profilesHash, listHash].every { value -> value ==~ /[0-9a-fA-F]{64}/ }) ) {
      throw new IllegalArgumentException('Supply the frozen TETHYS_KOFAM_PROFILES_SHA256 and TETHYS_KOFAM_KO_LIST_SHA256')
    }
    task.ext.verified_dir = 'kofam'
    return """
    set -euo pipefail
    printf '%s  profiles.tar.gz\\n%s  ko_list\\n' '${profilesHash}' '${listHash}' | sha256sum -c -
    tar -xzf profiles.tar.gz
    python <<'PY'
from itertools import islice
from pathlib import Path
import subprocess

with Path('ko_list').open(encoding='utf-8') as handle:
    if handle.readline().split()[:1] != ['knum'] or not handle.readline().strip():
        raise ValueError('Invalid or empty plaintext ko_list')

profiles = list(islice(Path('profiles').rglob('*.hmm'), 500))
if len(profiles) < 500:
    raise ValueError('Frozen release contains fewer than 500 HMMs')
for path in profiles:
    with path.open('rb') as handle:
        header = handle.read(4096)
    if b'HMMER3' not in header[:12] or 0 in header:
        raise ValueError(f'Invalid HMM: {path}')
    subprocess.run(['hmmstat', path], stdout=subprocess.DEVNULL, check=True)
PY
    """
  }

  def explicitDb = (kofam_param != null && kofam_param.toString().trim() != '')
  def dbDir = (explicitDb ? kofam_param : "${projectDir}/databases/kofam").toString()
  def dbDirEsc = shellQuote(dbDir)
  def downloaderEsc = shellQuote("${projectDir}/bin/tethys-download-kofam-db.py")
  def stubFlag = new File("${dbDir}/.stub").exists()
  task.ext.verified_dir = dbDir

  if( stubFlag ) {
    if( explicitDb ) {
      return """
      set -euo pipefail
      test -f '${dbDirEsc}/.stub'
      """.stripIndent()
    }
    return """
    set -euo pipefail

    mkdir -p '${dbDirEsc}/profiles'
    touch '${dbDirEsc}/ko_list'
    """.stripIndent()
  }

  if( explicitDb ) {
    return """
    set -euo pipefail

    if [ ! -d '${dbDirEsc}' ] || [ ! -d '${dbDirEsc}/profiles' ] || [ ! -s '${dbDirEsc}/ko_list' ]; then
      echo "[VERIFY_KOFAM_DB] Explicit --kofam_db '${dbDir}' is read-only and missing profiles/ or non-empty ko_list." >&2
      exit 1
    fi

    python - '${dbDirEsc}/ko_list' <<'PY'
import sys
from pathlib import Path
with Path(sys.argv[1]).open('r', encoding='utf-8') as handle:
    header = handle.readline().split()[:1]
    first_data = handle.readline().strip()
    if header != ['knum'] or not first_data:
        raise ValueError('Explicit --kofam_db ko_list is empty or missing knum header/entries')
PY

    sample_bad=0
    count=0
    while IFS= read -r -d '' hmm_file; do
      [ -z "\$hmm_file" ] && continue
      count=\$((count+1))
      if ! head -c 12 "\$hmm_file" | grep -q "HMMER3"; then
        sample_bad=1
        break
      fi
      if python -c "import sys; data=open(sys.argv[1],'rb').read(4096); sys.exit(0 if 0 in data else 1)" "\$hmm_file"; then
        sample_bad=1
        break
      fi
      if ! hmmstat "\$hmm_file" >/dev/null 2>&1; then
        sample_bad=1
        break
      fi
      if [ "\$count" -ge 500 ]; then
        break
      fi
    done < <(find '${dbDirEsc}/profiles' -type f -name "*.hmm" -print0 2>/dev/null || true)

    hmm_n=\$(find '${dbDirEsc}/profiles' -type f -name "*.hmm" 2>/dev/null | wc -l | tr -d '[:space:]')
    if [ -z "\$hmm_n" ]; then
      hmm_n=0
    fi
    if [ "\$count" -eq 0 ] || [ "\$sample_bad" -eq 1 ] || [ "\$hmm_n" -lt 500 ]; then
      echo "[VERIFY_KOFAM_DB] Explicit --kofam_db '${dbDir}' is read-only and contains incomplete or invalid HMM profiles (count=\${hmm_n})." >&2
      exit 1
    fi
    """.stripIndent()
  }

  """
  set -euo pipefail

  mkdir -p '${dbDirEsc}'

  need_db=0
  if [ ! -d '${dbDirEsc}/profiles' ] || [ ! -f '${dbDirEsc}/ko_list' ]; then
    need_db=1
  else
    sample_bad=0
    count=0
    while IFS= read -r -d '' hmm_file; do
      [ -z "\$hmm_file" ] && continue
      count=\$((count+1))
      if ! head -c 12 "\$hmm_file" | grep -q "HMMER3"; then
        sample_bad=1
        break
      fi
      if python -c "import sys; data=open(sys.argv[1],'rb').read(4096); sys.exit(0 if 0 in data else 1)" \"\$hmm_file\"; then
        sample_bad=1
        break
      fi
      if [ "\$count" -ge 500 ]; then
        break
      fi
    done < <(find '${dbDirEsc}/profiles' -type f -name "*.hmm" -print0 2>/dev/null || true)

    hmm_n=\$(find '${dbDirEsc}/profiles' -type f -name "*.hmm" 2>/dev/null | wc -l | tr -d '[:space:]')
    if [ -z "\$hmm_n" ]; then
      hmm_n=0
    fi
    if [ "\$count" -eq 0 ] || [ "\$sample_bad" -eq 1 ] || [ "\$hmm_n" -lt 500 ]; then
      need_db=1
    fi
  fi

  if [ "\$need_db" -eq 1 ]; then
    echo "[VERIFY_KOFAM_DB] Database missing or invalid in ${dbDir}. Attempting download/repair..." >&2
    python '${downloaderEsc}' --outdir '${dbDirEsc}' || {
      echo "[VERIFY_KOFAM_DB] Auto-download failed. Please download KOfam DB manually into ${dbDir}." >&2
      exit 1
    }
  fi

  if [ -d '${dbDirEsc}/profiles' ]; then
    bad=0
    count=0
    while IFS= read -r -d '' hmm_file; do
      [ -z "\$hmm_file" ] && continue
      if ! hmmstat "\$hmm_file" >/dev/null 2>&1; then
        bad=1
        break
      fi
      count=\$((count+1))
      if [ "\$count" -ge 500 ]; then
        break
      fi
    done < <(find '${dbDirEsc}/profiles' -type f -name "*.hmm" -print0 2>/dev/null || true)

    if [ "\$bad" -eq 1 ]; then
      echo "[VERIFY_KOFAM_DB] Detected invalid HMM profile(s) via hmmstat. Refreshing KOfam DB..." >&2
      rm -rf '${dbDirEsc}/profiles' || true
      rm -f '${dbDirEsc}/profiles.tar.gz' || true
      python '${downloaderEsc}' --outdir '${dbDirEsc}' || {
        echo "[VERIFY_KOFAM_DB] Auto-download/repair failed. Please (re)download KOfam DB manually into ${dbDir}." >&2
        exit 1
      }
    fi
  fi
  """.stripIndent()
}
