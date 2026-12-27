nextflow.enable.types = true

/******************************************************
 * Tethys-NF: Nextflow DSL2 pipeline (build | profile | merge | all)
 ******************************************************/

include { CLUSTER_SKANI        } from './modules/cluster_skani.nf'
include { PRODIGAL_PYRO        } from './modules/prodigal_pyro.nf'
include { CONCAT_KOFAM         } from './modules/concat_kofam.nf'
include { BUILD_MANIFEST       } from './modules/build_manifest.nf'
include { TETHYS_PREPROCESS    } from './modules/tethys_preprocess.nf'
include { TETHYS_INDEX         } from './modules/tethys_index.nf'
include { VERIFY_KOFAM_DB      } from './modules/verify_kofam_db.nf'
include { KOFAM_SCAN           } from './modules/kofam_scan.nf'
include { VERIFY_EGGNOG_DB     } from './modules/verify_eggnog_db.nf'
include { CLUSTER_PROTEINS     } from './modules/cluster_proteins.nf'
include { EGGNOG_MAPPER        } from './modules/eggnog_mapper.nf'
include { MERGE_ANNOTATIONS    } from './modules/merge_annotations.nf'
include { RECORD_KOFAM_META    } from './modules/record_kofam_meta.nf'
include { INGEST_MGNIFY        } from './modules/ingest_mgnify.nf'
include { FETCH_MGNIFY_CATALOGUES } from './modules/fetch_mgnify_catalogues.nf'
include { INSPECT_GTDB_SYLDB   } from './modules/inspect_gtdb_syldb.nf'
include { SYLPH_SCREEN         } from './modules/sylph_screen.nf'
include { COLLECT_GTDB_HITS    } from './modules/collect_gtdb_hits.nf'
include { FETCH_GTDB_GENOMES   } from './modules/fetch_gtdb_genomes.nf'
include { VERIFY_CHECKM2_DB    } from './modules/verify_checkm2_db.nf'
include { CHECKM2              } from './modules/checkm2.nf'
include { PROFILE_TAX          } from './modules/profile_tax.nf'
include { PROFILE_FUNC         } from './modules/profile_func.nf'
include { MERGE_ARTIFACTS      } from './modules/merge_artifacts.nf'

params {
  mode: String = 'all'
  genomes_dir: String? = null
  samplesheet: String? = null
  reads: String? = null
  outdir: String = 'results'
  threads: Integer = 8
  kofam_db: String? = null
  annotation_backend: String = 'kofamscan'
  eggnog_db: String? = null
  eggnog_mode: String = 'diamond'
  eggnog_cpus: Integer? = null
  eggnog_dbmem: Boolean = false
  eggnog_extra_args: String = ''
  cluster_proteins: Boolean = false
  protein_clustering_mode: String = 'linclust'
  mmseqs_min_seq_id: Float = 0.90
  mmseqs_cov: Float = 0.80
  mmseqs_cov_mode: Integer = 0
  annotation_chunk_size: Integer = 0
  record_annotation_provenance: Boolean = true
  index_all_cds: Boolean = true
  full_db_checksum: Boolean = false
  mgnify_dir: String? = null
  mgnify_manifest: String? = null
  mgnify_catalogues: String? = null
  mgnify_cache_dir: String? = null
  mgnify_metadata: String? = null
  allow_mixed_annotations: Boolean = false
  gtdb_syldb: String? = null
  prefilter_min_ani: Float = 95.0
  prefilter_min_kmers: Integer = 50
  prefilter_min_count_correct: Integer = 3
  prefilter_min_abundance: Float = 0.0
  prefilter_min_samples: Integer = 1
  prefilter_max_species: Integer = 0
  prefilter_sylph_options: String = ''
  gtdb_strain_mode: String = 'representatives'
  gtdb_metadata: String? = null
  gtdb_max_strains_per_species: Integer = 5
  gtdb_min_completeness: Float = 90.0
  gtdb_max_contamination: Float = 5.0
  gtdb_genomes_dir: String? = null
  gtdb_fetch_source: String = 'local_then_ncbi'
  gtdb_cache_dir: String? = null
  gtdb_mirror_url: String? = null
  gtdb_checksum_manifest: String? = null
  gtdb_fail_on_missing: Boolean = true
  prefilter_dedup_policy: String = 'prefer_local'
  checkm2_db: String? = null
  pathway_db: String? = null
  pathway_db_sha256: String? = null
  index_dir: String? = null
  index_manifest_sha256: String? = null
  skip_checkm2: Boolean = false
  kofam_cpus: Integer? = null
  salmon_include_mappings: Boolean = false
  salmon_alignment_format: String = 'sam'
}

record SampleReads {
  sample_id: String
  fastq_1: Path
  fastq_2: Path
}

def requireParam(value, flag, runMode) {
  def normalized = (value instanceof CharSequence) ? value.toString().trim() : value
  if( normalized == null || (normalized instanceof CharSequence && !normalized) ) {
    throw new IllegalArgumentException("Missing --${flag} when running in mode '${runMode}'.")
  }
  return normalized
}

def requireNonEmptyItems(items, label) {
  if( items.isEmpty() ) {
    throw new IllegalArgumentException("${label} is empty.")
  }
  return items
}

def pathLocator(path) {
  return path.scheme == 'file' ? path.toAbsolutePath().toString() : path.toUriString()
}

def stripTrailingSlashes(locator) {
  return locator.toString().replaceAll('(?<=[^:/])/+$', '')
}

def canonicalLocalLocator(locator) {
  if( locator == null ) {
    return null
  }
  def text = stripTrailingSlashes(locator).trim()
  if( !text ) {
    return null
  }
  if( text.contains('://') ) {
    return text
  }
  def p = file(text, glob: false).toAbsolutePath().normalize()
  return java.nio.file.Files.exists(p) ? p.toRealPath().toString() : p.toString()
}

def writeRevisionStamp(workDir, name, revisionLines) {
  if( !revisionLines || revisionLines.isEmpty() ) {
    return null
  }
  def stampDir = workDir.resolve('.tethys_revisions')
  java.nio.file.Files.createDirectories(stampDir)
  def stampPath = stampDir.resolve("${name}.rev")
  def payload = revisionLines.join('\n') + '\n'
  if( !java.nio.file.Files.isRegularFile(stampPath) || stampPath.text != payload ) {
    stampPath.text = payload
  }
  return stampPath
}

def sha256FileHex(path) {
  def md = java.security.MessageDigest.getInstance('SHA-256')
  java.nio.file.Files.newInputStream(path).withCloseable { stream ->
    def dis = new java.security.DigestInputStream(stream, md)
    dis.transferTo(java.io.OutputStream.nullOutputStream())
  }
  return md.digest().collect { b -> String.format('%02x', b & 0xff) }.join('')
}

def verifyLocalIndexArtifact(idxRoot, md5Manifest, normalizedManifest, relStr) {
  if( !normalizedManifest.containsKey(relStr) ) {
    throw new IllegalArgumentException("Index md5hashes.json (${md5Manifest}) is missing required digest entry for '${relStr}'")
  }
  def targetFile = idxRoot.resolve(relStr)
  if( !targetFile.isFile() ) {
    throw new IllegalArgumentException("Missing required index artifact listed in md5hashes.json: ${targetFile}")
  }
  def actualMd5 = md5FileHex(targetFile)
  def expectedMd5 = normalizedManifest[relStr]
  if( actualMd5 != expectedMd5 ) {
    throw new IllegalArgumentException(
      "MD5 mismatch for index artifact '${relStr}' (${targetFile}): expected ${expectedMd5}, got ${actualMd5}"
    )
  }
}

def verifyLocalIndexManifest(idxRoot, runMode, expectedManifestSha) {
  def salmonRequiredFiles = [
    'seq.bin', 'info.json', 'pre_indexing.log', 'ref_indexing.log',
    'ctable.bin', 'refAccumLengths.bin', 'mphf.bin', 'versionInfo.json',
    'duplicate_clusters.tsv', 'ctg_offsets.bin', 'reflengths.bin',
    'pos.bin', 'refseq.bin', 'complete_ref_lens.bin', 'rank.bin'
  ]
  def md5Manifest = idxRoot.resolve('md5hashes.json')
  if( !md5Manifest.isFile() ) {
    def reason = expectedManifestSha != null
      ? "Missing index md5hashes.json required by --index_manifest_sha256: ${md5Manifest}"
      : "Missing index md5hashes.json required for verified ${runMode} workflow: ${md5Manifest}"
    throw new IllegalArgumentException(reason)
  }
  if( expectedManifestSha != null ) {
    def actualManifestSha = sha256FileHex(md5Manifest)
    if( actualManifestSha != expectedManifestSha ) {
      throw new IllegalArgumentException(
        "SHA-256 mismatch for index md5hashes.json (${md5Manifest}): expected ${expectedManifestSha}, got ${actualManifestSha}"
      )
    }
  }
  def parsedManifest = new groovy.json.JsonSlurper().parse(md5Manifest.toFile())
  if( !(parsedManifest instanceof Map) ) {
    throw new IllegalArgumentException("Malformed index md5hashes.json (expected JSON object): ${md5Manifest}")
  }
  def normalizedManifest = [:]
  def knownRoots = ['database/', 'salmon_index/', 'logs/', 'tmp/']
  parsedManifest.each { rawRel, expectedMd5 ->
    def key = rawRel.toString().replace('\\', '/').replaceFirst('^\\./', '')
    def canonical = key
    if( key != 'config.json' && !knownRoots.any { key.startsWith(it) } ) {
      if( key.endsWith('/config.json') ) {
        canonical = 'config.json'
      } else {
        def matchedPrefix = knownRoots.find { prefix -> key.lastIndexOf("/${prefix}") != -1 }
        if( matchedPrefix != null ) {
          canonical = key.substring(key.lastIndexOf("/${matchedPrefix}") + 1)
        }
      }
    }
    def normMd5 = expectedMd5.toString().trim().toLowerCase()
    if( normalizedManifest.containsKey(canonical) && normalizedManifest[canonical] != normMd5 ) {
      throw new IllegalArgumentException("Conflicting manifest entries for '${canonical}' in ${md5Manifest}")
    }
    normalizedManifest[canonical] = normMd5
  }

  // Verify config.json BEFORE parsing it
  verifyLocalIndexArtifact(idxRoot, md5Manifest, normalizedManifest, 'config.json')
  def cfgPath = idxRoot.resolve('config.json')
  def idxCfg = new groovy.json.JsonSlurper().parse(cfgPath.toFile())
  def cfgMap = (idxCfg instanceof Map) ? idxCfg : [:]

  def requiredArtifacts = new LinkedHashSet<String>([
    'config.json',
    'database/gene_to_data.pkl.gz',
    'database/genome_to_data.pkl.gz'
  ])
  if( cfgMap.contains_pathways == true ) {
    requiredArtifacts.add('database/modules_table.tsv')
  }
  if( runMode == 'profile' || cfgMap.contains_genome_filepaths == true || idxRoot.resolve('database/genomes.syldb').isFile() || normalizedManifest.containsKey('database/genomes.syldb') ) {
    requiredArtifacts.add('database/genomes.syldb')
  }
  salmonRequiredFiles.each { fn ->
    requiredArtifacts.add("salmon_index/${fn}".toString())
  }
  def salmonDir = idxRoot.resolve('salmon_index')
  if( java.nio.file.Files.isDirectory(salmonDir) ) {
    java.nio.file.Files.walk(salmonDir).withCloseable { stream ->
      stream.filter { p -> java.nio.file.Files.isRegularFile(p) }.forEach { p ->
        def relPath = idxRoot.relativize(p)
        def parts = (0..<relPath.getNameCount()).collect { idx -> relPath.getName(idx).toString() }
        requiredArtifacts.add(parts.join('/'))
      }
    }
  }
  normalizedManifest.keySet().each { relKey ->
    if( relKey.toString().startsWith('salmon_index/') ) {
      requiredArtifacts.add(relKey.toString())
    }
  }

  requiredArtifacts.each { relStr ->
    verifyLocalIndexArtifact(idxRoot, md5Manifest, normalizedManifest, relStr)
  }

  if( cfgMap.contains_pathways == true && cfgMap.pathway_db_sha256 ) {
    def expectedPwSha = cfgMap.pathway_db_sha256.toString().trim().toLowerCase()
    def pwFile = idxRoot.resolve('database/modules_table.tsv')
    def actualPwSha = sha256FileHex(pwFile)
    if( actualPwSha != expectedPwSha ) {
      throw new IllegalArgumentException(
        "SHA-256 mismatch for index database/modules_table.tsv (${pwFile}): expected ${expectedPwSha}, got ${actualPwSha}"
      )
    }
  }
}

def md5FileHex(path) {
  def md = java.security.MessageDigest.getInstance('MD5')
  java.nio.file.Files.newInputStream(path).withCloseable { stream ->
    def dis = new java.security.DigestInputStream(stream, md)
    dis.transferTo(java.io.OutputStream.nullOutputStream())
  }
  return md.digest().collect { b -> String.format('%02x', b & 0xff) }.join('')
}

def computeDirRevision(dirPath, maxDepth, fullContentHash) {
  if( dirPath == null || !java.nio.file.Files.exists(dirPath) ) {
    return []
  }
  def root = dirPath.toAbsolutePath().normalize()
  def files = []
  def totalBytes = 0L
  if( java.nio.file.Files.isRegularFile(root) ) {
    def sz = java.nio.file.Files.size(root)
    def mtime = java.nio.file.Files.getLastModifiedTime(root).toInstant().toString()
    def digest = (fullContentHash || sz <= 16L * 1024L * 1024L) ? sha256FileHex(root) : 'stat'
    return ["${root.fileName}\t${sz}\t${mtime}\t${digest}".toString()]
  }
  def opts = [type: 'file', hidden: true]
  if( maxDepth > 0 ) {
    opts.maxDepth = maxDepth
  }
  nextflow.file.FileHelper.visitFiles(opts, root, '**') { entry ->
    def sz = java.nio.file.Files.size(entry)
    totalBytes += sz
    files.add(entry)
  }
  files.sort { a, b -> root.relativize(a).toString() <=> root.relativize(b).toString() }
  def hashAll = fullContentHash || (files.size() <= 64 && totalBytes <= 16L * 1024L * 1024L)
  def entries = []
  files.each { entry ->
    def rel = root.relativize(entry).toString()
    def sz = java.nio.file.Files.size(entry)
    def mtime = java.nio.file.Files.getLastModifiedTime(entry).toInstant().toString()
    def digest = (hashAll || rel == 'ko_list') ? sha256FileHex(entry) : 'stat'
    entries.add("${rel}\t${sz}\t${mtime}\t${digest}".toString())
  }
  return entries
}

def computeGtdbCacheRevision(cachePath, isLocalOnly, fullContentHash) {
  if( cachePath == null || !java.nio.file.Files.isDirectory(cachePath) ) {
    return []
  }
  def root = cachePath.toAbsolutePath().normalize()
  def originMap = [:]
  if( !isLocalOnly ) {
    def originPath = root.resolve('.tethys_cache_origin.json')
    if( java.nio.file.Files.isRegularFile(originPath) ) {
      try {
        def parsed = new groovy.json.JsonSlurper().parse(originPath.toFile())
        if( parsed instanceof Map ) {
          parsed.each { k, v -> originMap[k.toString()] = v.toString() }
        }
      } catch( Exception ignored ) {
        originMap = [:]
      }
    }
  }
  def files = []
  def totalBytes = 0L
  nextflow.file.FileHelper.visitFiles([type: 'file', hidden: false], root, '**') { entry ->
    def sz = java.nio.file.Files.size(entry)
    totalBytes += sz
    files.add(entry)
  }
  files.sort { a, b -> root.relativize(a).toString() <=> root.relativize(b).toString() }
  def hashAll = fullContentHash || !originMap.isEmpty() || (files.size() <= 64 && totalBytes <= 16L * 1024L * 1024L)
  def entries = []
  files.each { entry ->
    def rel = root.relativize(entry).toString()
    def sz = java.nio.file.Files.size(entry)
    def mtime = java.nio.file.Files.getLastModifiedTime(entry).toInstant().toString()
    def digest = (hashAll || originMap.containsKey(rel)) ? sha256FileHex(entry) : 'stat'
    if( !isLocalOnly && originMap.containsKey(rel) && originMap[rel] == digest ) {
      return
    }
    entries.add("${rel}\t${sz}\t${mtime}\t${digest}".toString())
  }
  return entries
}

def resolveKofamRelease(kofamDb) {
  def root = file(stripTrailingSlashes(kofamDb), glob: false)
  def archive = root.resolve('profiles.tar.gz')
  def koList = root.resolve('ko_list')
  [archive, koList].each { target ->
    if( !target.isFile() ) {
      throw new IllegalArgumentException("Missing frozen KOfam object: ${pathLocator(target)}")
    }
  }
  return [archive: archive, ko_list: koList]
}

def resolveSamplesheetFile(samplesheet, rawValue, columnName) {
  def text = rawValue?.toString()?.trim()
  if( !text ) {
    throw new IllegalArgumentException("Samplesheet column '${columnName}' is missing or empty")
  }

  if( samplesheet.scheme == 'file' || text.startsWith('s3://') ) {
    def direct = file(text, glob: false)
    if( direct.isFile() ) {
      return direct
    }
  }

  if( !text.contains('://') && !text.startsWith('/') ) {
    def fromSheet = samplesheet.parent.resolve(text).normalize()
    if( fromSheet.isFile() ) {
      return fromSheet
    }
  }

  throw new IllegalArgumentException("Samplesheet ${columnName} path not found: '${text}'")
}

def loadSamplesheet(samplesheet) {
  def sheet = (samplesheet instanceof java.nio.file.Path) ? samplesheet : file(samplesheet, checkIfExists: true, glob: false)
  return channel.of(sheet)
    .flatMap { csv -> csv.splitCsv(header: true) }
    .map { row ->
      def sampleId = row.sample_id?.toString()
      if( !sampleId?.trim() || sampleId == '.' || sampleId == '..' ||
          sampleId.any { character -> '/\\*?[]{}'.contains(character) } ) {
        throw new IllegalArgumentException("Invalid samplesheet sample_id: '${sampleId}'")
      }
      def fastq1 = resolveSamplesheetFile(samplesheet, row.fastq_1, 'fastq_1')
      def fastq2 = resolveSamplesheetFile(samplesheet, row.fastq_2, 'fastq_2')
      if( fastq1 == fastq2 ) {
        throw new IllegalArgumentException("R1 and R2 resolve to the same file for sample '${sampleId}'")
      }
      record(
        sample_id: sampleId,
        fastq_1: fastq1,
        fastq_2: fastq2
      )
    }
    .toList()
    .flatMap { samples ->
      requireNonEmptyItems(samples, "Samplesheet '${samplesheet}'")
      def seen = new HashSet<String>()
      def duplicate = samples.find { sample -> !seen.add(sample.sample_id) }
      if( duplicate != null ) {
        throw new IllegalArgumentException("Duplicate samplesheet sample_id: '${duplicate.sample_id}'")
      }
      samples
    }
}

def readMate(read) {
  def name = read.name
  if( name ==~ "(?i)^.+[._-]R1(?:_001)?\\.(?:fastq|fq)(?:\\.gz)?\$" ) {
    return 'R1'
  }
  if( name ==~ "(?i)^.+[._-]R2(?:_001)?\\.(?:fastq|fq)(?:\\.gz)?\$" ) {
    return 'R2'
  }
  throw new IllegalArgumentException("Could not infer R1/R2 mate from FASTQ filename: ${name}")
}

def readSampleId(read) {
  return read.name.replaceFirst("(?i)[._-]R[12](?:_001)?\\.(?:fastq|fq)(?:\\.gz)?\$", '')
}

def loadReadGlob(readsPattern) {
  log.warn "[tethys-nf] --reads is deprecated for typed workflows; prefer --samplesheet with columns sample_id,fastq_1,fastq_2."
  return channel.fromPath(readsPattern, checkIfExists: true)
    .map { read -> tuple(readSampleId(read), read) }
    .groupTuple()
    .map { sample_id, reads ->
      def r1s = reads.findAll { read -> readMate(read) == 'R1' }
      def r2s = reads.findAll { read -> readMate(read) == 'R2' }
      if( r1s.size() != 1 || r2s.size() != 1 ) {
        throw new IllegalArgumentException("Expected exactly one R1 and one R2 for sample '${sample_id}', found R1=${r1s.size()} R2=${r2s.size()}")
      }
      record(
        sample_id: sample_id.toString(),
        fastq_1: r1s[0],
        fastq_2: r2s[0]
      )
    }
}

def loadSampleReads(samplesheet, readsPattern, runMode) {
  if( samplesheet && readsPattern ) {
    throw new IllegalArgumentException("Provide either --samplesheet or deprecated --reads when running in mode '${runMode}', not both.")
  }
  if( samplesheet ) {
    return loadSamplesheet(file(samplesheet, checkIfExists: true, glob: false))
  }
  if( readsPattern ) {
    return loadReadGlob(readsPattern)
  }
  throw new IllegalArgumentException("Missing --samplesheet when running in mode '${runMode}' (or use deprecated --reads).")
}

def computeEggnogDbRevision(dbDir) {
  return computeDirRevision(dbDir, 2, params.full_db_checksum == true)
}

def collectMgnifyManifestFiles(manifestPath) {
  def parent = manifestPath.toAbsolutePath().normalize().parent
  def text = manifestPath.text
  def firstLine = text.readLines().find { l -> l.trim() }
  def delim = (firstLine && firstLine.contains('\t')) ? '\t' : ','
  def rows = manifestPath.splitCsv(header: true, sep: delim)
  def pathCols = ['assembly', 'eggnog_tsv', 'gff', 'ffn', 'faa']
  def staged = [] as List
  def seenNames = [:]
  rows.each { row ->
    pathCols.each { col ->
      def raw = row[col]?.toString()?.trim()
      if( raw ) {
        def resolved = (raw.startsWith('/') || raw.contains('://'))
          ? file(raw, glob: false)
          : parent.resolve(raw).normalize()
        if( !resolved.isFile() ) {
          throw new IllegalArgumentException("MGnify manifest ${col} path not found: '${raw}' (resolved relative to '${parent}')")
        }
        if( seenNames.containsKey(resolved.name) && seenNames[resolved.name] != resolved ) {
          throw new IllegalArgumentException("Duplicate filename in --mgnify_manifest: '${resolved.name}'")
        }
        if( !seenNames.containsKey(resolved.name) ) {
          seenNames[resolved.name] = resolved
          staged.add(resolved)
        }
      }
    }
  }
  return staged.sort { a, b -> a.name <=> b.name }
}

def findGenomeCollisionMessage(deNovoFiles, mgnifyFiles) {
  def seenStems = [:]
  def seenNames = [:]
  def msg = null
  (deNovoFiles + mgnifyFiles).each { f ->
    if( msg == null && seenNames.containsKey(f.name) ) {
      msg = "Duplicate genome filename across sources: '${f.name}'"
    }
    seenNames[f.name] = f
    if( msg == null && seenStems.containsKey(f.baseName) ) {
      msg = "Duplicate genome ID across sources: '${f.baseName}'"
    }
    seenStems[f.baseName] = f
  }
  return msg
}

def normalizeMgnifyCatalogues(rawValue) {
  def rawStr = (rawValue ?: '').toString().trim()
  if( !rawStr ) {
    throw new IllegalArgumentException("--mgnify_catalogues must contain at least one EBI MGnify catalogue name or URL.")
  }
  def normalized = []
  def seen = [] as Set
  rawStr.split(',').each { part ->
    def tok = part.trim()
    if( !tok ) { return }
    if( tok ==~ /.*\s.*/ ) {
      throw new IllegalArgumentException("Whitespace is not allowed in --mgnify_catalogues entry: '${tok}'")
    }
    if( tok.startsWith('http://') || tok.startsWith('https://') || tok.startsWith('ftp://') ) {
      def uri = new java.net.URI(tok)
      if( uri.query || uri.fragment ) {
        throw new IllegalArgumentException("Unexpected query or fragment in --mgnify_catalogues URL: '${tok}'")
      }
      def host = (uri.host ?: '').toLowerCase()
      if( !(host in ['www.ebi.ac.uk', 'ebi.ac.uk', 'ftp.ebi.ac.uk']) ) {
        throw new IllegalArgumentException("Unrecognized EBI MGnify host '${host}' in --mgnify_catalogues URL: '${tok}'")
      }
      def rawSegs = (uri.rawPath ?: '').split('/').findAll { it }
      if( rawSegs.any { it == '.' || it == '..' } ) {
        throw new IllegalArgumentException("Invalid path traversal in --mgnify_catalogues URL: '${tok}'")
      }
      if( rawSegs.contains('genome-catalogues') ) {
        def idx = rawSegs.indexOf('genome-catalogues')
        def tail = rawSegs.drop(idx + 1)
        if( tail.size() != 1 ) {
          throw new IllegalArgumentException("Expected exactly one catalogue ID after 'genome-catalogues/' in URL: '${tok}'")
        }
        tok = tail[0]
      } else if( rawSegs.contains('mgnify_genomes') ) {
        def idx = rawSegs.indexOf('mgnify_genomes')
        def tail = rawSegs.drop(idx + 1)
        if( tail.size() != 2 ) {
          throw new IllegalArgumentException("Expected exactly '<biome>/<version>' after 'mgnify_genomes/' in URL: '${tok}'")
        }
        tok = "${tail[0]}/${tail[1]}"
      } else {
        throw new IllegalArgumentException("Unrecognized EBI MGnify catalogue URL: '${tok}'")
      }
    }
    tok = tok.replaceAll('^/+|/+$', '')
    if( tok.split('/').any { it == '.' || it == '..' } ) {
      throw new IllegalArgumentException("Invalid path traversal in --mgnify_catalogues entry: '${part.trim()}'")
    }
    if( !tok.contains('/') ) {
      def m = (tok =~ /^([A-Za-z0-9][A-Za-z0-9._-]*)-(v\d+(?:-\d+)*)$/)
      if( !m.matches() ) {
        throw new IllegalArgumentException("Invalid --mgnify_catalogues entry '${part.trim()}'. Use '<biome>/<version>' (e.g. 'human-skin/v1.0'), catalogue ID (e.g. 'human-skin-v1-0'), or an EBI MGnify URL.")
      }
      tok = "${m.group(1)}/${m.group(2).replace('-', '.')}"
    }
    if( !(tok ==~ /^[A-Za-z0-9][A-Za-z0-9._-]*\/v\d+(?:\.\d+)*$/) ) {
      throw new IllegalArgumentException("Invalid normalized --mgnify_catalogues entry '${tok}' (from '${part.trim()}').")
    }
    if( !seen.add(tok) ) {
      throw new IllegalArgumentException("Duplicate MGnify catalogue in --mgnify_catalogues: '${tok}'")
    }
    normalized.add(tok)
  }
  if( normalized.isEmpty() ) {
    throw new IllegalArgumentException("--mgnify_catalogues must contain at least one EBI MGnify catalogue name or URL.")
  }
  return normalized.join(',')
}

def validateAnnotationParams(runMode, cloud) {
  def backend = (params.annotation_backend ?: 'kofamscan').toString()
  if( !(backend in ['kofamscan', 'pykofamsearch', 'eggnog']) ) {
    throw new IllegalArgumentException("Unsupported --annotation_backend '${backend}'. Choose from: kofamscan, pykofamsearch, eggnog.")
  }
  if( !(params.eggnog_mode in ['diamond', 'mmseqs']) ) {
    throw new IllegalArgumentException("Unsupported --eggnog_mode '${params.eggnog_mode}'. Choose from: diamond, mmseqs.")
  }
  if( !(params.protein_clustering_mode in ['linclust', 'exact']) ) {
    throw new IllegalArgumentException("Unsupported --protein_clustering_mode '${params.protein_clustering_mode}'. Choose from: linclust, exact.")
  }
  if( params.mmseqs_min_seq_id <= 0.0 || params.mmseqs_min_seq_id > 1.0 ) {
    throw new IllegalArgumentException("--mmseqs_min_seq_id must be in (0.0, 1.0], got ${params.mmseqs_min_seq_id}")
  }
  if( params.mmseqs_cov <= 0.0 || params.mmseqs_cov > 1.0 ) {
    throw new IllegalArgumentException("--mmseqs_cov must be in (0.0, 1.0], got ${params.mmseqs_cov}")
  }
  if( !(params.mmseqs_cov_mode in [0, 1, 2]) ) {
    throw new IllegalArgumentException("--mmseqs_cov_mode must be 0, 1, or 2, got ${params.mmseqs_cov_mode}")
  }
  if( params.threads == null || params.threads < 1 ) {
    throw new IllegalArgumentException("--threads must be >= 1, got ${params.threads}")
  }
  if( params.kofam_cpus != null && params.kofam_cpus < 0 ) {
    throw new IllegalArgumentException("--kofam_cpus must be >= 0 (0 uses automatic sizing), got ${params.kofam_cpus}")
  }
  if( params.eggnog_cpus != null && params.eggnog_cpus < 1 ) {
    throw new IllegalArgumentException("--eggnog_cpus must be >= 1, got ${params.eggnog_cpus}")
  }
  if( params.annotation_chunk_size < 0 ) {
    throw new IllegalArgumentException("--annotation_chunk_size must be >= 0, got ${params.annotation_chunk_size}")
  }
  def mgnifySources = [params.mgnify_dir, params.mgnify_manifest, params.mgnify_catalogues].findAll { it != null && it.toString().trim() != '' }
  if( mgnifySources.size() > 1 ) {
    throw new IllegalArgumentException("Provide only one of --mgnify_dir, --mgnify_manifest, or --mgnify_catalogues.")
  }
  if( params.mgnify_catalogues != null ) {
    normalizeMgnifyCatalogues(params.mgnify_catalogues)
    if( !(runMode in ['build', 'all']) ) {
      throw new IllegalArgumentException("--mgnify_catalogues is only valid in --mode build or --mode all, not '${runMode}'.")
    }
  }
  if( params.mgnify_cache_dir != null ) {
    def rawCache = params.mgnify_cache_dir.toString().trim()
    if( !rawCache || rawCache.contains('://') || rawCache.contains('\n') || rawCache.contains('\r') ) {
      throw new IllegalArgumentException("--mgnify_cache_dir must be a local filesystem directory path, got '${params.mgnify_cache_dir}'")
    }
  }
  if( params.prefilter_min_ani < 0.0 || params.prefilter_min_ani > 100.0 ) {
    throw new IllegalArgumentException("--prefilter_min_ani must be in [0, 100], got ${params.prefilter_min_ani}")
  }
  if( params.prefilter_min_kmers < 1 ) {
    throw new IllegalArgumentException("--prefilter_min_kmers must be >= 1, got ${params.prefilter_min_kmers}")
  }
  if( params.prefilter_min_count_correct < 1 ) {
    throw new IllegalArgumentException("--prefilter_min_count_correct must be >= 1, got ${params.prefilter_min_count_correct}")
  }
  if( params.prefilter_min_abundance < 0.0 || params.prefilter_min_abundance > 100.0 ) {
    throw new IllegalArgumentException("--prefilter_min_abundance must be in [0, 100], got ${params.prefilter_min_abundance}")
  }
  if( params.prefilter_min_samples < 1 ) {
    throw new IllegalArgumentException("--prefilter_min_samples must be >= 1, got ${params.prefilter_min_samples}")
  }
  if( params.prefilter_max_species < 0 ) {
    throw new IllegalArgumentException("--prefilter_max_species must be >= 0, got ${params.prefilter_max_species}")
  }
  if( params.gtdb_max_strains_per_species < 0 ) {
    throw new IllegalArgumentException("--gtdb_max_strains_per_species must be >= 0, got ${params.gtdb_max_strains_per_species}")
  }
  if( params.gtdb_min_completeness < 0.0 || params.gtdb_min_completeness > 100.0 ) {
    throw new IllegalArgumentException("--gtdb_min_completeness must be in [0, 100], got ${params.gtdb_min_completeness}")
  }
  if( params.gtdb_max_contamination < 0.0 || params.gtdb_max_contamination > 100.0 ) {
    throw new IllegalArgumentException("--gtdb_max_contamination must be in [0, 100], got ${params.gtdb_max_contamination}")
  }
  if( params.gtdb_mirror_url != null && !(params.gtdb_mirror_url.toString().trim() ==~ /^https?:\/\/.+/) ) {
    throw new IllegalArgumentException("--gtdb_mirror_url must be an http:// or https:// URL, got '${params.gtdb_mirror_url}'")
  }
  if( !(params.gtdb_strain_mode in ['representatives', 'conspecific']) ) {
    throw new IllegalArgumentException("Unsupported --gtdb_strain_mode '${params.gtdb_strain_mode}'. Choose from: representatives, conspecific.")
  }
  if( !(params.gtdb_fetch_source in ['local_then_ncbi', 'local_only', 'local_then_mirror', 'gtdb_ftp']) ) {
    throw new IllegalArgumentException("Unsupported --gtdb_fetch_source '${params.gtdb_fetch_source}'.")
  }
  if( !(params.prefilter_dedup_policy in ['prefer_local', 'error']) ) {
    throw new IllegalArgumentException("Unsupported --prefilter_dedup_policy '${params.prefilter_dedup_policy}'.")
  }
  if( params.gtdb_syldb && !(runMode in ['build', 'all']) ) {
    throw new IllegalArgumentException("--gtdb_syldb is only valid in --mode build or --mode all, not '${runMode}'.")
  }
  if( params.pathway_db_sha256 != null && !(params.pathway_db_sha256.toString().trim() ==~ /^[0-9a-fA-F]{64}$/) ) {
    throw new IllegalArgumentException("--pathway_db_sha256 must be a 64-character hex SHA-256 digest, got '${params.pathway_db_sha256}'")
  }
  if( params.index_manifest_sha256 != null && !(params.index_manifest_sha256.toString().trim() ==~ /^[0-9a-fA-F]{64}$/) ) {
    throw new IllegalArgumentException("--index_manifest_sha256 must be a 64-character hex SHA-256 digest, got '${params.index_manifest_sha256}'")
  }
  if( !(params.salmon_alignment_format in ['sam', 'bam', 'sorted.bam']) ) {
    throw new IllegalArgumentException("Unsupported --salmon_alignment_format '${params.salmon_alignment_format}'. Expected 'sam', 'bam', or 'sorted.bam'.")
  }
  if( !cloud && (runMode in ['build', 'all']) ) {
    def hasLocalGenomes = (params.genomes_dir != null && params.genomes_dir.toString().trim() != '')
    def hasGtdb = (params.gtdb_syldb != null && params.gtdb_syldb.toString().trim() != '')
    def hasDeNovo = hasLocalGenomes || hasGtdb
    def hasMgnify = (params.mgnify_dir != null || params.mgnify_manifest != null || params.mgnify_catalogues != null)
    if( !hasDeNovo && !hasMgnify ) {
      throw new IllegalArgumentException("Missing genome inputs when running in mode '${runMode}': supply --genomes_dir, --mgnify_dir, --mgnify_manifest, --mgnify_catalogues, or --gtdb_syldb.")
    }
    if( hasGtdb ) {
      def syldbPath = file(canonicalLocalLocator(params.gtdb_syldb), glob: false)
      if( !syldbPath.isFile() ) {
        throw new IllegalArgumentException("Missing --gtdb_syldb file: ${params.gtdb_syldb}")
      }
      if( params.gtdb_strain_mode == 'conspecific' && !params.gtdb_metadata ) {
        throw new IllegalArgumentException("--gtdb_metadata is required when --gtdb_strain_mode conspecific.")
      }
      if( params.gtdb_fetch_source == 'local_only' && !params.gtdb_genomes_dir && !params.gtdb_cache_dir ) {
        throw new IllegalArgumentException("--gtdb_genomes_dir (or --gtdb_cache_dir) is required when --gtdb_fetch_source local_only.")
      }
      if( params.gtdb_fetch_source == 'local_then_mirror' && !params.gtdb_mirror_url ) {
        throw new IllegalArgumentException("--gtdb_mirror_url is required when --gtdb_fetch_source local_then_mirror.")
      }
      if( params.gtdb_fetch_source == 'gtdb_ftp' && !params.gtdb_mirror_url ) {
        throw new IllegalArgumentException(
          "GTDB FTP distributes species-representative release tarballs rather than per-accession FASTA files; " +
          "use --gtdb_fetch_source local_then_ncbi, extract the GTDB tarball into --gtdb_genomes_dir with " +
          "--gtdb_fetch_source local_only, or supply a per-accession --gtdb_mirror_url."
        )
      }
    }
    if( hasDeNovo && hasMgnify && backend != 'eggnog' ) {
      if( !params.allow_mixed_annotations ) {
        throw new IllegalArgumentException(
          "Combining pre-annotated MGnify (eggNOG) genomes with --annotation_backend '${backend}' mixes KO calling methods. " +
          "Use --annotation_backend eggnog for parity, or pass --allow_mixed_annotations true to explicitly override."
        )
      }
      log.warn "[tethys-nf] Combining MGnify (eggNOG) genomes with --annotation_backend '${backend}' under --allow_mixed_annotations true"
    }
    if( hasDeNovo && backend == 'eggnog' ) {
      def eggRaw = params.eggnog_db?.toString()?.trim()
      if( hasLocalGenomes || !hasMgnify ) {
        def eggDb = requireParam(params.eggnog_db, 'eggnog_db', runMode).toString()
        def eggPath = file(canonicalLocalLocator(eggDb), glob: false)
        if( !eggPath.isDirectory() ) {
          throw new IllegalArgumentException("Missing --eggnog_db directory: ${eggDb}")
        }
      } else if( eggRaw ) {
        // Defer nonexistent --eggnog_db failure until nonEmptyDeNovo fires (allows zero-GTDB MGnify fallback)
        def eggPath = file(canonicalLocalLocator(eggRaw), glob: false)
        if( !eggPath.isDirectory() ) {
          log.warn "[tethys-nf] --eggnog_db '${eggRaw}' is not currently a directory; will fail if GTDB pre-filtering selects de-novo genomes."
        }
      }
    }
    def pwRaw = requireParam(params.pathway_db, 'pathway_db', runMode).toString().trim()
    if( pwRaw.toLowerCase() != 'packaged' ) {
      def pwPath = file(canonicalLocalLocator(pwRaw), glob: false)
      if( pwPath.isDirectory() ) {
        pwPath = pwPath.resolve('modules_table.tsv')
      }
      if( !pwPath.isFile() ) {
        throw new IllegalArgumentException("Missing --pathway_db file: ${pwRaw}")
      }
      if( params.pathway_db_sha256 != null ) {
        def expectedPwSha = params.pathway_db_sha256.toString().trim().toLowerCase()
        def actualPwSha = sha256FileHex(pwPath)
        if( actualPwSha != expectedPwSha ) {
          throw new IllegalArgumentException(
            "SHA-256 mismatch for --pathway_db (${pwRaw}): expected ${expectedPwSha}, got ${actualPwSha}"
          )
        }
      }
    }
  }
  if( !cloud && (runMode in ['profile', 'merge']) ) {
    def rawIdx = params.index_dir?.toString()?.trim()
    def idxRoot = rawIdx
      ? file(canonicalLocalLocator(rawIdx), glob: false)
      : file(stripTrailingSlashes(params.outdir), glob: false).resolve('build/tethys/index')
    def md5Manifest = idxRoot.resolve('md5hashes.json')
    if( params.index_manifest_sha256 != null ) {
      verifyLocalIndexManifest(idxRoot, runMode, params.index_manifest_sha256.toString().trim().toLowerCase())
    } else if( runMode == 'profile' && (md5Manifest.isFile() || idxRoot.resolve('database').isDirectory() || idxRoot.resolve('salmon_index').isDirectory()) ) {
      verifyLocalIndexManifest(idxRoot, runMode, null)
    } else if( runMode == 'merge' && md5Manifest.isFile() ) {
      verifyLocalIndexManifest(idxRoot, runMode, null)
    }
  }
}

workflow build_phase {
  take:
    genomes_dir: String?
    kofam_db: String?
    annotation_backend: String
    pathway_db: String?
    checkm2_db: String?
    skip_checkm2: Boolean
    screen_reads: Channel<SampleReads>

  main:
    cloud = workflow.profile.tokenize(',').contains('awsbatch')
    hasLocalGenomes = (genomes_dir != null && genomes_dir.toString().trim() != '')
    hasGtdb = (!cloud && params.gtdb_syldb != null && params.gtdb_syldb.toString().trim() != '')
    hasDeNovo = hasLocalGenomes || hasGtdb
    hasMgnify = (!cloud && (params.mgnify_dir != null || params.mgnify_manifest != null || params.mgnify_catalogues != null))

    if( hasLocalGenomes ) {
      genomesRoot = stripTrailingSlashes(genomes_dir)
      localGenomeFiles = channel
        .fromPath("${genomesRoot}/*.fna", checkIfExists: false)
        .mix(channel.fromPath("${genomesRoot}/*.fa", checkIfExists: false))
        .mix(channel.fromPath("${genomesRoot}/*.fasta", checkIfExists: false))
        .mix(channel.fromPath("${genomesRoot}/**/*.fna", checkIfExists: false))
        .mix(channel.fromPath("${genomesRoot}/**/*.fa", checkIfExists: false))
        .mix(channel.fromPath("${genomesRoot}/**/*.fasta", checkIfExists: false))
        .toSortedList { left, right -> left.toString() <=> right.toString() }
        .map { files -> requireNonEmptyItems(files, "--genomes_dir '${genomes_dir}' did not contain any uncompressed .fna, .fa, or .fasta files") }
    } else {
      localGenomeFiles = channel.value([])
    }

    if( hasMgnify ) {
      mgMetaPath = params.mgnify_metadata ? file(canonicalLocalLocator(params.mgnify_metadata), checkIfExists: true, glob: false) : null
      if( params.mgnify_catalogues != null ) {
        mgCataloguesNorm = normalizeMgnifyCatalogues(params.mgnify_catalogues)
        mgCacheDir = params.mgnify_cache_dir ? canonicalLocalLocator(params.mgnify_cache_dir) : "${projectDir}/databases/mgnify"
        mgBaseUrl = (env('TETHYS_MGNIFY_BASE_URL') ?: 'https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes').toString().trim()
        mgFetchOut = FETCH_MGNIFY_CATALOGUES(
          channel.value(mgCataloguesNorm),
          channel.value(mgCacheDir),
          channel.value(!skip_checkm2),
          channel.value(mgBaseUrl)
        )
        mgnify_out = INGEST_MGNIFY(
          mgFetchOut.map { rec -> rec.catalogues_dir },
          channel.value(null),
          channel.value([]),
          mgMetaPath ? channel.value(mgMetaPath) : mgFetchOut.map { rec -> rec.metadata },
          channel.value(mgMetaPath ? computeDirRevision(mgMetaPath, 0, params.full_db_checksum == true) : []),
          channel.value(!skip_checkm2)
        )
      } else {
        mgDirPath = params.mgnify_dir ? file(canonicalLocalLocator(params.mgnify_dir), checkIfExists: true, glob: false) : null
        mgManifestPath = params.mgnify_manifest ? file(canonicalLocalLocator(params.mgnify_manifest), checkIfExists: true, glob: false) : null
        mgManifestFiles = mgManifestPath ? collectMgnifyManifestFiles(mgManifestPath) : []
        mgInputRev = (mgDirPath
          ? computeDirRevision(mgDirPath, 0, params.full_db_checksum == true)
          : (computeDirRevision(mgManifestPath, 0, params.full_db_checksum == true) +
             mgManifestFiles.collectMany { f -> computeDirRevision(f, 0, params.full_db_checksum == true) })) +
          (mgMetaPath ? computeDirRevision(mgMetaPath, 0, params.full_db_checksum == true) : [])
        mgnify_out = INGEST_MGNIFY(
          channel.value(mgDirPath),
          channel.value(mgManifestPath),
          channel.value(mgManifestFiles),
          channel.value(mgMetaPath),
          channel.value(mgInputRev),
          channel.value(!skip_checkm2)
        )
      }
      mgnifyAssemblies = mgnify_out.map { rec ->
        def inv = new groovy.json.JsonSlurper().parse(rec.inventory)
        inv.genomes.collect { g -> rec.out_dir.resolve(g.assembly) }.sort { a, b -> a.name <=> b.name }
      }
      mgnifyExistingIds = mgnify_out.map { rec ->
        def inv = new groovy.json.JsonSlurper().parse(rec.inventory)
        inv.genomes.collect { g ->
          def gid = g.genome_id?.toString() ?: ''
          def orig = g.original_assembly_name?.toString() ?: ''
          orig ? "${gid}\t${orig}".toString() : gid
        }.findAll { row -> row }.unique().sort()
      }
      mgnifyFfns = mgnify_out.map { rec ->
        def inv = new groovy.json.JsonSlurper().parse(rec.inventory)
        inv.genomes.collect { g -> rec.out_dir.resolve(g.cds) }.sort { a, b -> a.name <=> b.name }
      }
      mgnifyFaas = mgnify_out.map { rec ->
        def inv = new groovy.json.JsonSlurper().parse(rec.inventory)
        inv.genomes.findAll { g -> g.faa != null }.collect { g -> rec.out_dir.resolve(g.faa) }.sort { a, b -> a.name <=> b.name }
      }
      mgnifyAnnCh = mgnify_out.map { rec -> rec.annotations }
      mgnifyInvCh = mgnify_out.map { rec -> rec.gene_inventory }
      mgnifyProvCh = mgnify_out.map { rec -> rec.provenance }
    } else {
      mgnifyAssemblies = channel.value([])
      mgnifyExistingIds = channel.value([])
      mgnifyFfns = channel.value([])
      mgnifyFaas = channel.value([])
      mgnifyAnnCh = channel.value(null)
      mgnifyInvCh = channel.value(null)
      mgnifyProvCh = channel.value(null)
    }

    if( hasGtdb ) {
      syldbPath = file(canonicalLocalLocator(params.gtdb_syldb), checkIfExists: true, glob: false)
      syldbCh = channel.value(syldbPath)
      syldbRevCh = channel.value(computeDirRevision(syldbPath, 0, params.full_db_checksum == true))
      inspectJson = INSPECT_GTDB_SYLDB(syldbCh, syldbRevCh, channel.value(params.full_db_checksum))
      screen_out = SYLPH_SCREEN(
        screen_reads,
        syldbCh,
        inspectJson,
        channel.value(params.prefilter_min_ani as Float),
        channel.value(params.prefilter_min_kmers),
        channel.value(params.prefilter_min_count_correct),
        channel.value(params.prefilter_sylph_options ?: '')
      )
      screenFiles = screen_out.map { rec -> rec.screen }.toSortedList { a, b -> a.name <=> b.name }
      existingIdsCh = localGenomeFiles
        .combine(mgnifyExistingIds)
        .map { loc, mgRows -> (loc.collect { f -> "${f.baseName}\t${f.name}".toString() } + mgRows).unique().sort() }
      gtdbMetaPath = params.gtdb_metadata ? file(canonicalLocalLocator(params.gtdb_metadata), checkIfExists: true, glob: false) : null
      gtdbMetaRev = gtdbMetaPath ? computeDirRevision(gtdbMetaPath, 0, params.full_db_checksum == true) : []
      hits_out = COLLECT_GTDB_HITS(
        screenFiles,
        channel.value(gtdbMetaPath),
        channel.value(gtdbMetaRev),
        channel.value(params.gtdb_strain_mode),
        channel.value(params.gtdb_max_strains_per_species),
        channel.value(params.gtdb_min_completeness as Float),
        channel.value(params.gtdb_max_contamination as Float),
        channel.value(params.prefilter_min_ani as Float),
        channel.value(params.prefilter_min_abundance as Float),
        channel.value(params.prefilter_min_samples),
        channel.value(params.prefilter_max_species),
        existingIdsCh,
        channel.value(params.prefilter_dedup_policy),
        channel.value(hasLocalGenomes || hasMgnify)
      )
      gtdbMirrorPath = params.gtdb_genomes_dir ? file(canonicalLocalLocator(params.gtdb_genomes_dir), checkIfExists: true, glob: false) : null
      gtdbMirrorRev = gtdbMirrorPath ? computeDirRevision(gtdbMirrorPath, 0, params.full_db_checksum == true) : []
      gtdbCacheLocator = canonicalLocalLocator(params.gtdb_cache_dir)
      gtdbCachePath = (gtdbCacheLocator && file(gtdbCacheLocator, glob: false).isDirectory()) ? file(gtdbCacheLocator, glob: false) : null
      gtdbCacheRev = computeGtdbCacheRevision(gtdbCachePath, params.gtdb_fetch_source == 'local_only', params.full_db_checksum == true)
      gtdbChecksumPath = params.gtdb_checksum_manifest ? file(canonicalLocalLocator(params.gtdb_checksum_manifest), checkIfExists: true, glob: false) : null
      fetch_out = FETCH_GTDB_GENOMES(
        hits_out.map { rec -> rec.selected },
        hits_out.map { rec -> rec.stats },
        inspectJson,
        channel.value(gtdbMirrorPath),
        channel.value(gtdbMirrorRev),
        channel.value(gtdbCacheLocator),
        channel.value(gtdbCacheRev),
        channel.value(params.gtdb_fetch_source),
        channel.value(params.gtdb_mirror_url),
        channel.value(gtdbChecksumPath),
        channel.value(params.prefilter_min_kmers),
        channel.value(params.prefilter_min_count_correct),
        channel.value(params.prefilter_sylph_options ?: ''),
        channel.value(params.gtdb_fail_on_missing),
        channel.value(hasLocalGenomes || hasMgnify)
      )
      fetchedGtdbFiles = fetch_out.map { rec ->
        def inv = new groovy.json.JsonSlurper().parse(rec.inventory)
        inv.genomes.collect { rel -> rec.genomes_dir.resolve(rel.toString().replaceFirst('^genomes/', '')) }.sort { a, b -> a.name <=> b.name }
      }
      prefilterMetaCh = fetch_out.map { rec -> rec.metadata }
    } else {
      fetchedGtdbFiles = channel.value([])
      prefilterMetaCh = channel.value(null)
    }

    if( hasDeNovo ) {
      deNovoGenomeFiles = localGenomeFiles
        .combine(fetchedGtdbFiles)
        .map { loc, gtdb ->
          def combined = (loc + gtdb).sort { a, b -> a.toString() <=> b.toString() }
          def collisionErr = findGenomeCollisionMessage(combined, [])
          if( collisionErr != null ) {
            error(collisionErr)
          }
          combined
        }
      deNovoGenomeQueue = deNovoGenomeFiles.flatMap { files -> [files] }
      nonEmptyDeNovo = deNovoGenomeQueue.filter { files -> !files.isEmpty() }
      emptyDeNovo = deNovoGenomeQueue.filter { files -> files.isEmpty() }
      deNovoGenomes = nonEmptyDeNovo.flatMap { files -> files }

      prodigal_out = PRODIGAL_PYRO(deNovoGenomes)
      faa = prodigal_out.map { genome -> genome.faa }
      ffn = prodigal_out.map { genome -> genome.ffn }
      deNovoFaaFiles = faa.toSortedList { left, right -> left.toString() <=> right.toString() }
      deNovoFfnFiles = ffn.toSortedList { left, right -> left.toString() <=> right.toString() }
      nonEmptyFaaFiles = deNovoFaaFiles.flatMap { files -> [files] }.filter { files -> !files.isEmpty() }

      useCanonicalMerge = (annotation_backend == 'eggnog' || params.cluster_proteins || hasMgnify || hasGtdb)

      if( params.cluster_proteins ) {
        cluster_prot_out = CLUSTER_PROTEINS(
          nonEmptyFaaFiles,
          channel.value(params.protein_clustering_mode),
          channel.value(params.mmseqs_min_seq_id as Float),
          channel.value(params.mmseqs_cov as Float),
          channel.value(params.mmseqs_cov_mode),
          channel.value(params.annotation_chunk_size)
        )
        annotationFaa = cluster_prot_out.flatMap { rec ->
          rec.chunks_dir.listFiles().findAll { f -> f.isFile() && f.name.endsWith('.faa') }.sort { a, b -> a.name <=> b.name }
        }
        clusterPayload = cluster_prot_out.map { rec ->
          [
            gene_inventory: rec.gene_inventory,
            protein_clusters: rec.clusters,
            chunk_reps: rec.chunk_reps,
            cluster_stats: rec.stats
          ]
        }
      } else {
        annotationFaa = faa
        clusterPayload = nonEmptyFaaFiles.map { ignored ->
          [
            gene_inventory: null,
            protein_clusters: null,
            chunk_reps: null,
            cluster_stats: null
          ]
        }
      }

      if( useCanonicalMerge ) {
        if( annotation_backend == 'eggnog' ) {
          eggnogTriggered = nonEmptyDeNovo.map { ignored ->
            def rawEgg = params.eggnog_db?.toString()?.trim()
            if( !rawEgg ) {
              error("Missing --eggnog_db: de-novo genomes require eggNOG-mapper annotation.")
            }
            def dbPath = file(canonicalLocalLocator(rawEgg), glob: false)
            if( !dbPath.isDirectory() ) {
              error("Missing --eggnog_db directory: ${rawEgg}")
            }
            [db_path: dbPath, db_rev: computeEggnogDbRevision(dbPath)]
          }
          eggnogMetaVal = VERIFY_EGGNOG_DB(
            eggnogTriggered.map { m -> m.db_path },
            channel.value(params.eggnog_mode),
            channel.value(params.full_db_checksum),
            eggnogTriggered.map { m -> m.db_rev }
          )
          eggnogDbAndMeta = eggnogTriggered.map { m -> m.db_path }.combine(eggnogMetaVal)
          eggnogPairs = annotationFaa.combine(eggnogDbAndMeta)
          eggnog_out = EGGNOG_MAPPER(
            eggnogPairs.map { pair -> pair[0] },
            eggnogPairs.map { pair -> pair[1] },
            eggnogPairs.map { pair -> pair[2] },
            channel.value(params.eggnog_mode),
            channel.value(params.eggnog_dbmem),
            channel.value(params.eggnog_extra_args ?: '')
          )
          annFiles = eggnog_out.toSortedList { left, right -> left.toString() <=> right.toString() }
          nonEmptyMergeRecord = nonEmptyFaaFiles.map { files -> [faa_files: files] }
            .combine(annFiles.map { files -> [ann_files: files] })
            .combine(clusterPayload)
            .combine(eggnogMetaVal.map { meta -> [db_metadata: meta] })
            .map { f, a, c, d ->
              [
                ann_files: a.ann_files,
                backend: 'eggnog',
                faa_files: f.faa_files,
                gene_inventory: c.gene_inventory,
                protein_clusters: c.protein_clusters,
                chunk_reps: c.chunk_reps,
                cluster_stats: c.cluster_stats,
                db_metadata: d.db_metadata,
                kofam_dir: null,
                kofam_db_path: null,
                kofam_rev: [],
                allow_mixed: params.allow_mixed_annotations
              ]
            }
        } else {
          resolvedKofamLocator = cloud ? kofam_db : canonicalLocalLocator(kofam_db)
          kofamRelease = cloud ? resolveKofamRelease(kofam_db) : null
          profilesArchive = channel.value(cloud ? kofamRelease.archive : null)
          effectiveKofamDir = cloud ? null : (resolvedKofamLocator ?: "${projectDir}/databases/kofam")
          localKofamPath = (!cloud && effectiveKofamDir && file(effectiveKofamDir, glob: false).isDirectory())
            ? file(effectiveKofamDir, glob: false)
            : null
          kofamRevList = localKofamPath ? computeDirRevision(localKofamPath, 0, params.full_db_checksum == true) : []
          localKofamRevStamp = cloud ? null : writeRevisionStamp(workflow.workDir, 'kofam', kofamRevList)
          koList = channel.value(cloud ? kofamRelease.ko_list : localKofamRevStamp)
          kofamTrigger = nonEmptyDeNovo.map { ignored -> resolvedKofamLocator }
          kofamDb = VERIFY_KOFAM_DB(kofamTrigger, profilesArchive, koList)
          kofamInput = annotationFaa
            .combine(kofamDb)
            .map { faa_file, db_dir -> tuple(faa_file, db_dir, annotation_backend) }
          kofam_out = KOFAM_SCAN(kofamInput, profilesArchive, koList)
          kofamFiles = kofam_out.toSortedList { left, right -> left.toString() <=> right.toString() }
          nonEmptyMergeRecord = nonEmptyFaaFiles.map { files -> [faa_files: files] }
            .combine(kofamFiles.map { files -> [ann_files: files] })
            .combine(clusterPayload)
            .combine(kofamDb.map { db -> [kofam_dir: db] })
            .map { f, a, c, k ->
              [
                ann_files: a.ann_files,
                backend: annotation_backend,
                faa_files: f.faa_files,
                gene_inventory: c.gene_inventory,
                protein_clusters: c.protein_clusters,
                chunk_reps: c.chunk_reps,
                cluster_stats: c.cluster_stats,
                db_metadata: null,
                kofam_dir: k.kofam_dir,
                kofam_db_path: localKofamPath,
                kofam_rev: kofamRevList,
                allow_mixed: params.allow_mixed_annotations
              ]
            }
        }

        emptyFallbackRecord = emptyDeNovo.map { ignored ->
          log.warn "[tethys-nf] 0 de-novo genomes available after GTDB pre-filtering; falling back to MGnify pre-annotated genomes only (skipping Prodigal, clustering, and de-novo annotation)."
          [
            ann_files: [],
            backend: 'eggnog',
            faa_files: [],
            gene_inventory: null,
            protein_clusters: null,
            chunk_reps: null,
            cluster_stats: null,
            db_metadata: null,
            kofam_dir: null,
            kofam_db_path: null,
            kofam_rev: [],
            allow_mixed: false
          ]
        }

        mergeInputs = nonEmptyMergeRecord.mix(emptyFallbackRecord)
        merged_ann = MERGE_ANNOTATIONS(
          mergeInputs.map { m -> m.ann_files },
          mergeInputs.map { m -> m.backend },
          mergeInputs.map { m -> m.faa_files },
          mergeInputs.map { m -> m.gene_inventory },
          mergeInputs.map { m -> m.protein_clusters },
          mergeInputs.map { m -> m.chunk_reps },
          mergeInputs.map { m -> m.cluster_stats },
          mergeInputs.map { m -> m.db_metadata },
          mergeInputs.map { m -> m.kofam_dir },
          mergeInputs.map { m -> m.kofam_db_path },
          mergeInputs.map { m -> m.kofam_rev },
          channel.value(params.full_db_checksum),
          mgnifyAnnCh,
          mgnifyInvCh,
          mgnifyProvCh,
          prefilterMetaCh,
          mergeInputs.map { m -> m.allow_mixed }
        )
        annotations = merged_ann.map { rec -> rec.annotations }
        annotationMeta = merged_ann.map { rec -> rec.metadata }
      } else {
        // Legacy v1.0.0 / awsbatch plain KOfam path (unclustered, no MGnify, no GTDB pre-filter)
        resolvedKofamLocator = cloud ? kofam_db : canonicalLocalLocator(kofam_db)
        kofamRelease = cloud ? resolveKofamRelease(kofam_db) : null
        profilesArchive = channel.value(cloud ? kofamRelease.archive : null)
        effectiveKofamDir = cloud ? null : (resolvedKofamLocator ?: "${projectDir}/databases/kofam")
        localKofamPath = (!cloud && effectiveKofamDir && file(effectiveKofamDir, glob: false).isDirectory())
          ? file(effectiveKofamDir, glob: false)
          : null
        kofamRevList = localKofamPath ? computeDirRevision(localKofamPath, 0, params.full_db_checksum == true) : []
        localKofamRevStamp = cloud ? null : writeRevisionStamp(workflow.workDir, 'kofam', kofamRevList)
        koList = channel.value(cloud ? kofamRelease.ko_list : localKofamRevStamp)
        kofamDbPathCh = channel.value(localKofamPath)
        kofamRevCh = channel.value(kofamRevList)
        kofamDb = VERIFY_KOFAM_DB(channel.value(resolvedKofamLocator), profilesArchive, koList)
        kofamInput = annotationFaa
          .combine(kofamDb)
          .map { faa_file, db_dir -> tuple(faa_file, db_dir, annotation_backend) }
        kofam_out = KOFAM_SCAN(kofamInput, profilesArchive, koList)
        kofamFiles = kofam_out.toSortedList { left, right -> left.toString() <=> right.toString() }
        annotations = CONCAT_KOFAM(kofamFiles)
        annotationMeta = (!cloud && params.record_annotation_provenance)
          ? RECORD_KOFAM_META(kofamDb, kofamDbPathCh, channel.value(annotation_backend), channel.value(params.full_db_checksum), kofamRevCh, prefilterMetaCh)
          : channel.value(null)
      }
    } else {
      // MGnify-only build: bypasses PRODIGAL_PYRO, DB verification, and annotation backends
      merged_ann = MERGE_ANNOTATIONS(
        channel.value([]),
        channel.value('eggnog'),
        channel.value([]),
        channel.value(null),
        channel.value(null),
        channel.value(null),
        channel.value(null),
        channel.value(null),
        channel.value(null),
        channel.value(null),
        channel.value([]),
        channel.value(params.full_db_checksum),
        mgnifyAnnCh,
        mgnifyInvCh,
        mgnifyProvCh,
        prefilterMetaCh,
        channel.value(false)
      )
      annotations = merged_ann.map { rec -> rec.annotations }
      annotationMeta = merged_ann.map { rec -> rec.metadata }
    }

    if( hasDeNovo && hasMgnify ) {
      genomeFiles = deNovoGenomeFiles
        .combine(mgnifyAssemblies)
        .map { dn, mg ->
          def collisionErr = findGenomeCollisionMessage(dn, mg)
          if( collisionErr != null ) {
            error(collisionErr)
          }
          (dn + mg).sort { a, b -> a.toString() <=> b.toString() }
        }
      ffnFiles = deNovoFfnFiles
        .combine(mgnifyFfns)
        .map { dn, mg -> (dn + mg).sort { a, b -> a.toString() <=> b.toString() } }
      faaFiles = deNovoFaaFiles
        .combine(mgnifyFaas)
        .map { dn, mg -> (dn + mg).sort { a, b -> a.toString() <=> b.toString() } }
    } else if( hasDeNovo ) {
      genomeFiles = deNovoGenomeFiles
      ffnFiles = deNovoFfnFiles
      faaFiles = deNovoFaaFiles
    } else {
      genomeFiles = mgnifyAssemblies
      ffnFiles = mgnifyFfns
      faaFiles = mgnifyFaas
    }

    genomePaths = genomeFiles.map { files -> files.collect { genome -> pathLocator(genome) } }
    cluster_out = CLUSTER_SKANI(genomeFiles)
    clusters = cluster_out.map { cluster -> cluster.clusters }

    manifest = BUILD_MANIFEST(genomePaths, ffnFiles, clusters)
    preprocess = TETHYS_PREPROCESS(manifest, annotations, ffnFiles, annotationMeta)
    def pathwayInput = null
    if( pathway_db ) {
      def pwTrim = pathway_db.toString().trim()
      if( !cloud && pwTrim.toLowerCase() == 'packaged' ) {
        pathwayInput = null
      } else {
        def resolvedPw = file(stripTrailingSlashes(pwTrim), checkIfExists: true, glob: false)
        if( !cloud && resolvedPw.isDirectory() ) {
          resolvedPw = resolvedPw.resolve('modules_table.tsv')
        }
        pathwayInput = resolvedPw
      }
    }
    index = TETHYS_INDEX(preprocess, genomeFiles, channel.value(pathwayInput))

    if( !skip_checkm2 ) {
      dmnd = channel.value(cloud ? file(checkm2_db, checkIfExists: true, glob: false) : null)
      checkm2Db = VERIFY_CHECKM2_DB(channel.value(checkm2_db), dmnd)
      checkm2Input = faaFiles.combine(checkm2Db)
      CHECKM2(checkm2Input, dmnd)
    } else {
      log.warn "[build_phase] Skipping CHECKM2 as requested (params.skip_checkm2=true)"
    }

  emit:
    index_dir = index
}

workflow profile_phase {
  take:
    reads: Channel<SampleReads>
    index_dir: Channel<Path>

  main:
    // Nextflow hashes a directory input without checking the files inside it.
    index_with_rev = index_dir.map { index ->
      def entries = computeDirRevision(index, 0, params.full_db_checksum == true)
      if( entries.isEmpty() ) {
        error("Index revision for '${pathLocator(index)}' is empty.")
      }
      tuple(index, entries)
    }
    profile_inputs = reads.combine(index_with_rev)
    tax_out = PROFILE_TAX(
      profile_inputs.map { sample, idx, rev -> sample },
      profile_inputs.map { sample, idx, rev -> idx },
      profile_inputs.map { sample, idx, rev -> rev }
    )
    func_out = PROFILE_FUNC(
      profile_inputs.map { sample, idx, rev -> sample },
      profile_inputs.map { sample, idx, rev -> idx },
      profile_inputs.map { sample, idx, rev -> rev }
    )
    tax_profiles = tax_out.map { tables -> tables.first().parent.parent }
      .toSortedList { left, right -> left.name <=> right.name }
    func_profiles = func_out.map { tables -> tables.first().parent.parent }
      .toSortedList { left, right -> left.name <=> right.name }

  emit:
    tax = tax_profiles
    func = func_profiles
}

workflow merge_phase {
  take:
    tax_profiles: Channel<List<Path>>
    func_profiles: Channel<List<Path>>
    index_dir: Channel<Path?>
    expected_samples: Channel<List<String>>
    require_provenance: Channel<Boolean>

  main:
    MERGE_ARTIFACTS(tax_profiles, func_profiles, index_dir, expected_samples, require_provenance)
}

def requireS3(value, name) {
  if( !(value && value.toString() ==~ /s3:\/\/[^\s\/]+\/[^\/].*/) ) {
    throw new IllegalArgumentException("AWS Batch requires an s3://bucket/key or prefix for ${name}")
  }
}

def checkBatchProcesses(runMode, building, profiling) {
  def scopes = [:]
  if( building ) {
    scopes.build_phase = ['CLUSTER_SKANI', 'PRODIGAL_PYRO', 'VERIFY_KOFAM_DB', 'KOFAM_SCAN',
                          'CONCAT_KOFAM', 'BUILD_MANIFEST', 'TETHYS_PREPROCESS', 'TETHYS_INDEX']
  }
  if( profiling ) {
    scopes.profile_phase = ['PROFILE_TAX', 'PROFILE_FUNC']
  }
  if( profiling || runMode == 'merge' ) {
    scopes.merge_phase = ['MERGE_ARTIFACTS']
  }

  // Use the pinned driver's selector precedence, including fully qualified overrides.
  def settings = nextflow.Global.session.config
  def memoryMiB = (env('TETHYS_AWS_REGISTERED_MEMORY_MIB') ?: '16384').toInteger()
  scopes.each { scope, names ->
    names.each { name ->
      def labels = name in ['PRODIGAL_PYRO', 'MERGE_ARTIFACTS'] ? [] : [name]
      def directives = new nextflow.script.ProcessConfig([label: labels])
      new nextflow.script.dsl.ProcessConfigBuilder(directives)
        .applyConfig(settings.process, name, name, "${scope}:${name}")
      def request = directives.createTaskConfig()
      def cpus = request.getCpus()
      def memory = request.getMemory()?.toMega()
      if( cpus < 1 || cpus > 8 || memory == null || memory < 1 || memory > memoryMiB || memory >= 32768 ) {
        throw new IllegalArgumentException("${name} requests ${cpus} vCPU and ${memory} MiB outside the Batch queue capacity")
      }
      if( !(request.getContainer() ==~ /[0-9]{12}\.dkr\.ecr\.us-west-2\.amazonaws\.com\/[a-z0-9._\/-]+@sha256:[0-9a-f]{64}/) ) {
        throw new IllegalArgumentException("${name} requires a private us-west-2 ECR image pinned by digest")
      }
    }
  }
  if( !settings.process.queue || !settings.aws.batch.jobRole ) {
    throw new IllegalArgumentException('Set TETHYS_AWS_QUEUE and TETHYS_AWS_JOB_ROLE from stack outputs')
  }
}

def checkBatchInputs(runMode) {
  if( workflow.stubRun ) {
    throw new IllegalArgumentException('AWS Batch refuses -stub-run in every mode')
  }
  if( !params.skip_checkm2 ) {
    throw new IllegalArgumentException('AWS Batch v1 requires --skip_checkm2 true in every mode')
  }
  if( workflow.profile != 'awsbatch' ) {
    throw new IllegalArgumentException('Select the awsbatch profile on its own')
  }
  def unsupportedV11 = []
  if( params.annotation_backend == 'eggnog' ) { unsupportedV11.add('--annotation_backend eggnog') }
  if( params.eggnog_db != null ) { unsupportedV11.add('--eggnog_db') }
  if( params.eggnog_mode != 'diamond' ) { unsupportedV11.add("--eggnog_mode ${params.eggnog_mode}") }
  if( params.eggnog_cpus != null ) { unsupportedV11.add('--eggnog_cpus') }
  if( params.eggnog_dbmem ) { unsupportedV11.add('--eggnog_dbmem') }
  if( (params.eggnog_extra_args ?: '').toString().trim() ) { unsupportedV11.add('--eggnog_extra_args') }
  if( params.cluster_proteins ) { unsupportedV11.add('--cluster_proteins') }
  if( params.protein_clustering_mode != 'linclust' ) { unsupportedV11.add("--protein_clustering_mode ${params.protein_clustering_mode}") }
  if( Math.abs((params.mmseqs_min_seq_id as double) - 0.90d) > 1e-9 ) { unsupportedV11.add('--mmseqs_min_seq_id') }
  if( Math.abs((params.mmseqs_cov as double) - 0.80d) > 1e-9 ) { unsupportedV11.add('--mmseqs_cov') }
  if( params.mmseqs_cov_mode != 0 ) { unsupportedV11.add('--mmseqs_cov_mode') }
  if( params.annotation_chunk_size != 0 ) { unsupportedV11.add('--annotation_chunk_size') }
  if( params.full_db_checksum ) { unsupportedV11.add('--full_db_checksum') }
  if( !params.index_all_cds ) { /* legacy awsbatch uses frozen v1.0 annotated-only container */ }
  if( params.mgnify_dir != null ) { unsupportedV11.add('--mgnify_dir') }
  if( params.mgnify_manifest != null ) { unsupportedV11.add('--mgnify_manifest') }
  if( params.mgnify_catalogues != null ) { unsupportedV11.add('--mgnify_catalogues') }
  if( params.mgnify_cache_dir != null ) { unsupportedV11.add('--mgnify_cache_dir') }
  if( params.mgnify_metadata != null ) { unsupportedV11.add('--mgnify_metadata') }
  if( params.allow_mixed_annotations ) { unsupportedV11.add('--allow_mixed_annotations') }
  if( params.gtdb_syldb != null ) { unsupportedV11.add('--gtdb_syldb') }
  if( params.gtdb_metadata != null ) { unsupportedV11.add('--gtdb_metadata') }
  if( params.gtdb_genomes_dir != null ) { unsupportedV11.add('--gtdb_genomes_dir') }
  if( params.gtdb_cache_dir != null ) { unsupportedV11.add('--gtdb_cache_dir') }
  if( params.gtdb_mirror_url != null ) { unsupportedV11.add('--gtdb_mirror_url') }
  if( params.gtdb_checksum_manifest != null ) { unsupportedV11.add('--gtdb_checksum_manifest') }
  if( params.gtdb_strain_mode != 'representatives' ) { unsupportedV11.add('--gtdb_strain_mode') }
  if( params.gtdb_fetch_source != 'local_then_ncbi' ) { unsupportedV11.add('--gtdb_fetch_source') }
  if( params.prefilter_dedup_policy != 'prefer_local' ) { unsupportedV11.add('--prefilter_dedup_policy') }
  if( Math.abs((params.prefilter_min_ani as double) - 95.0d) > 1e-9 ) { unsupportedV11.add('--prefilter_min_ani') }
  if( params.prefilter_min_kmers != 50 ) { unsupportedV11.add('--prefilter_min_kmers') }
  if( params.prefilter_min_count_correct != 3 ) { unsupportedV11.add('--prefilter_min_count_correct') }
  if( Math.abs((params.prefilter_min_abundance as double) - 0.0d) > 1e-9 ) { unsupportedV11.add('--prefilter_min_abundance') }
  if( params.prefilter_min_samples != 1 ) { unsupportedV11.add('--prefilter_min_samples') }
  if( params.prefilter_max_species != 0 ) { unsupportedV11.add('--prefilter_max_species') }
  if( (params.prefilter_sylph_options ?: '').toString().trim() ) { unsupportedV11.add('--prefilter_sylph_options') }
  if( params.gtdb_max_strains_per_species != 5 ) { unsupportedV11.add('--gtdb_max_strains_per_species') }
  if( Math.abs((params.gtdb_min_completeness as double) - 90.0d) > 1e-9 ) { unsupportedV11.add('--gtdb_min_completeness') }
  if( Math.abs((params.gtdb_max_contamination as double) - 5.0d) > 1e-9 ) { unsupportedV11.add('--gtdb_max_contamination') }
  if( !params.gtdb_fail_on_missing ) { unsupportedV11.add('--gtdb_fail_on_missing') }
  if( params.pathway_db_sha256 != null ) { unsupportedV11.add('--pathway_db_sha256') }
  if( params.index_manifest_sha256 != null ) { unsupportedV11.add('--index_manifest_sha256') }
  if( params.salmon_include_mappings ) { unsupportedV11.add('--salmon_include_mappings') }
  if( params.salmon_alignment_format != 'sam' ) { unsupportedV11.add('--salmon_alignment_format') }
  if( !unsupportedV11.isEmpty() ) {
    throw new IllegalArgumentException("v1.1 catalog-scale features are not supported on awsbatch: ${unsupportedV11.join(', ')}")
  }
  def building = runMode in ['build', 'all']
  def profiling = runMode in ['profile', 'all']
  requireS3(pathLocator(workflow.workDir), 'workDir (-w)')
  requireS3(params.outdir, '--outdir')
  if( building ) {
    requireS3(params.genomes_dir, '--genomes_dir')
    requireS3(params.kofam_db, '--kofam_db')
    if( params.pathway_db ) {
      requireS3(params.pathway_db, '--pathway_db')
    }
    def hashes = ['TETHYS_KOFAM_PROFILES_SHA256', 'TETHYS_KOFAM_KO_LIST_SHA256', 'TETHYS_PATHWAY_DB_SHA256']
    hashes.each { key ->
      if( !(env(key) ==~ /[0-9a-fA-F]{64}/) ) {
        throw new IllegalArgumentException("Set ${key} from the frozen reference manifest")
      }
    }
  }
  if( profiling ) {
    requireS3(params.samplesheet ?: params.reads, '--samplesheet or --reads')
  }
  if( runMode == 'profile' || (runMode == 'merge' && params.index_dir) ) {
    requireS3(params.index_dir, '--index_dir')
  }
  checkBatchProcesses(runMode, building, profiling)
  if( building ) {
    resolveKofamRelease(params.kofam_db)
    if( params.pathway_db && !file(stripTrailingSlashes(params.pathway_db), glob: false).isFile() ) {
      throw new IllegalArgumentException("Missing frozen pathway database: ${params.pathway_db}")
    }
  }
  if( profiling && params.samplesheet && !file(stripTrailingSlashes(params.samplesheet), glob: false).isFile() ) {
    throw new IllegalArgumentException("Missing S3 samplesheet: ${params.samplesheet}")
  }
  if( runMode == 'profile' || (runMode == 'merge' && params.index_dir) ) {
    if( !file(stripTrailingSlashes(params.index_dir), glob: false).isDirectory() ) {
      throw new IllegalArgumentException("Missing S3 index directory: ${params.index_dir}")
    }
  }
  if( runMode == 'merge' ) {
    def outRoot = file(stripTrailingSlashes(params.outdir), glob: false)
    ['tax', 'func'].each { branch ->
      def root = outRoot.resolve("profile/${branch}")
      if( !root.isDirectory() ) {
        throw new IllegalArgumentException("Missing published S3 profile root: ${pathLocator(root)}")
      }
    }
  }
}

workflow {
  main:
    runMode = (params.mode ?: 'all').toString()
    isCloud = workflow.profile.tokenize(',').contains('awsbatch')
    if( isCloud ) {
      checkBatchInputs(runMode)
    }
    validateAnnotationParams(runMode, isCloud)

    if( runMode == 'build' ) {
      buildReads = params.gtdb_syldb ? loadSampleReads(params.samplesheet, params.reads, runMode) : channel.empty()
      build_phase(
        params.genomes_dir,
        params.kofam_db,
        params.annotation_backend,
        params.pathway_db,
        params.checkm2_db,
        params.skip_checkm2,
        buildReads
      )
    }
    else if( runMode == 'profile' ) {
      samples = loadSampleReads(params.samplesheet, params.reads, runMode)
      indexChannel = channel.value(file(stripTrailingSlashes(requireParam(params.index_dir, 'index_dir', runMode)), checkIfExists: true, glob: false))
      profiles = profile_phase(samples, indexChannel)
      expectedSamples = samples.map { s -> s.sample_id }.toSortedList()
      merge_phase(profiles.tax, profiles.func, indexChannel, expectedSamples, channel.value(!isCloud))
    }
    else if( runMode == 'all' ) {
      samples = loadSampleReads(params.samplesheet, params.reads, runMode)
      indexChannel = build_phase(
        params.genomes_dir,
        params.kofam_db,
        params.annotation_backend,
        params.pathway_db,
        params.checkm2_db,
        params.skip_checkm2,
        samples
      )
      profiles = profile_phase(samples, indexChannel)
      expectedSamples = samples.map { s -> s.sample_id }.toSortedList()
      merge_phase(profiles.tax, profiles.func, indexChannel, expectedSamples, channel.value(!isCloud))
    }
    else if( runMode == 'merge' ) {
      outRoot = file(stripTrailingSlashes(params.outdir), glob: false)
      defaultIndex = outRoot.resolve('build/tethys/index')
      mergeIndex = params.index_dir ? file(stripTrailingSlashes(params.index_dir), checkIfExists: true, glob: false) : (defaultIndex.exists() ? defaultIndex : null)
      indexChannel = channel.value(mergeIndex)
      taxRoot = outRoot.resolve('profile/tax')
      funcRoot = outRoot.resolve('profile/func')
      if( !taxRoot.isDirectory() ) {
        throw new IllegalArgumentException("Missing published profile root: ${pathLocator(taxRoot)}")
      }
      if( !funcRoot.isDirectory() ) {
        throw new IllegalArgumentException("Missing published profile root: ${pathLocator(funcRoot)}")
      }
      taxProfiles = channel.value([taxRoot])
      funcProfiles = channel.value([funcRoot])
      requireMergeProv = (!isCloud && params.index_manifest_sha256 != null)
      merge_phase(taxProfiles, funcProfiles, indexChannel, channel.value([]), channel.value(requireMergeProv))
    }
    else {
      throw new IllegalArgumentException("Unsupported params.mode '${params.mode}'. Choose from: build, profile, merge, all.")
    }
}
