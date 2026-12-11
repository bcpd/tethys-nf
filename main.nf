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
  checkm2_db: String? = null
  pathway_db: String? = null
  index_dir: String? = null
  skip_checkm2: Boolean = false
  kofam_cpus: Integer? = null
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

workflow build_phase {
  take:
    genomes_dir: String
    kofam_db: String?
    annotation_backend: String
    pathway_db: String?
    checkm2_db: String?
    skip_checkm2: Boolean

  main:
    genomesRoot = stripTrailingSlashes(genomes_dir)
    genomeFiles = channel
      .fromPath("${genomesRoot}/*.fna", checkIfExists: false)
      .mix(channel.fromPath("${genomesRoot}/*.fa", checkIfExists: false))
      .mix(channel.fromPath("${genomesRoot}/*.fasta", checkIfExists: false))
      .mix(channel.fromPath("${genomesRoot}/**/*.fna", checkIfExists: false))
      .mix(channel.fromPath("${genomesRoot}/**/*.fa", checkIfExists: false))
      .mix(channel.fromPath("${genomesRoot}/**/*.fasta", checkIfExists: false))
      .toSortedList { left, right -> left.toString() <=> right.toString() }
      .map { files -> requireNonEmptyItems(files, "--genomes_dir '${genomes_dir}' did not contain any uncompressed .fna, .fa, or .fasta files") }
    genomePaths = genomeFiles
      .map { files -> files.collect { genome -> pathLocator(genome) } }
    genomes = genomeFiles
      .flatMap { files -> files }

    cluster_out = CLUSTER_SKANI(genomeFiles)
    prodigal_out = PRODIGAL_PYRO(genomes)
    faa = prodigal_out.map { genome -> genome.faa }
    ffn = prodigal_out.map { genome -> genome.ffn }
    faaFiles = faa.toSortedList { left, right -> left.toString() <=> right.toString() }
    ffnFiles = ffn.toSortedList { left, right -> left.toString() <=> right.toString() }
    clusters = cluster_out.map { cluster -> cluster.clusters }

    cloud = workflow.profile.tokenize(',').contains('awsbatch')
    kofamRelease = cloud ? resolveKofamRelease(kofam_db) : null
    profilesArchive = channel.value(cloud ? kofamRelease.archive : null)
    koList = channel.value(cloud ? kofamRelease.ko_list : null)
    kofamDb = VERIFY_KOFAM_DB(channel.value(kofam_db), profilesArchive, koList)
    kofamInput = faa
      .combine(kofamDb)
      .map { faa_file, db_dir -> tuple(faa_file, db_dir, annotation_backend) }
    kofam_out = KOFAM_SCAN(kofamInput, profilesArchive, koList)
    kofamFiles = kofam_out.toSortedList { left, right -> left.toString() <=> right.toString() }

    annotations = CONCAT_KOFAM(kofamFiles)
    manifest = BUILD_MANIFEST(genomePaths, ffnFiles, clusters)
    preprocess = TETHYS_PREPROCESS(manifest, annotations, ffnFiles)
    index = TETHYS_INDEX(preprocess, genomeFiles, channel.value(pathway_db ? file(stripTrailingSlashes(pathway_db), checkIfExists: true, glob: false) : null))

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
    index_revision = index_dir.map { index ->
      def entries = []
      nextflow.file.FileHelper.visitFiles([type: 'file', hidden: true], index, '**') { entry ->
        entries.add("${index.relativize(entry)}\t${java.nio.file.Files.size(entry)}\t${entry.lastModified()}".toString())
      }
      if( entries.isEmpty() ) {
        error("Index revision for '${pathLocator(index)}' is empty.")
      }
      entries.sort()
    }
    tax_out = PROFILE_TAX(reads, index_dir, index_revision)
    func_out = PROFILE_FUNC(reads, index_dir, index_revision)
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

  main:
    MERGE_ARTIFACTS(tax_profiles, func_profiles, index_dir)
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
    if( !params.skip_checkm2 ) {
      scopes.build_phase.addAll(['VERIFY_CHECKM2_DB', 'CHECKM2'])
    }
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
  if( workflow.profile != 'awsbatch' ) {
    throw new IllegalArgumentException('Select the awsbatch profile on its own')
  }
  def building = runMode in ['build', 'all']
  def profiling = runMode in ['profile', 'all']
  requireS3(pathLocator(workflow.workDir), 'workDir (-w)')
  requireS3(params.outdir, '--outdir')
  if( building ) {
    requireS3(params.genomes_dir, '--genomes_dir')
    requireS3(params.kofam_db, '--kofam_db')
    if( !params.skip_checkm2 ) {
      requireS3(params.checkm2_db, '--checkm2_db')
      if( !params.checkm2_db.endsWith('.dmnd') || params.checkm2_db.any { c -> '*?[]{}'.contains(c) } ) {
        throw new IllegalArgumentException('--checkm2_db must name one frozen .dmnd object')
      }
    }
    if( params.pathway_db ) {
      requireS3(params.pathway_db, '--pathway_db')
    }
    def hashes = ['TETHYS_KOFAM_PROFILES_SHA256', 'TETHYS_KOFAM_KO_LIST_SHA256', 'TETHYS_PATHWAY_DB_SHA256']
    if( !params.skip_checkm2 ) {
      hashes.add('TETHYS_CHECKM2_SHA256')
    }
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
    if( !params.skip_checkm2 && !file(params.checkm2_db, glob: false).isFile() ) {
      throw new IllegalArgumentException("Missing frozen CheckM2 database: ${params.checkm2_db}")
    }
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
    if( workflow.profile.tokenize(',').contains('awsbatch') ) {
      checkBatchInputs(runMode)
    }

    if( runMode == 'build' ) {
      genomesDir = requireParam(params.genomes_dir, 'genomes_dir', runMode).toString()
      build_phase(
        genomesDir,
        params.kofam_db,
        params.annotation_backend,
        params.pathway_db,
        params.checkm2_db,
        params.skip_checkm2
      )
    }
    else if( runMode == 'profile' ) {
      samples = loadSampleReads(params.samplesheet, params.reads, runMode)
      indexChannel = channel.value(file(stripTrailingSlashes(requireParam(params.index_dir, 'index_dir', runMode)), checkIfExists: true, glob: false))
      profiles = profile_phase(samples, indexChannel)
      merge_phase(profiles.tax, profiles.func, indexChannel)
    }
    else if( runMode == 'all' ) {
      genomesDir = requireParam(params.genomes_dir, 'genomes_dir', runMode).toString()
      samples = loadSampleReads(params.samplesheet, params.reads, runMode)
      indexChannel = build_phase(
        genomesDir,
        params.kofam_db,
        params.annotation_backend,
        params.pathway_db,
        params.checkm2_db,
        params.skip_checkm2
      )
      profiles = profile_phase(samples, indexChannel)
      merge_phase(profiles.tax, profiles.func, indexChannel)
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
      merge_phase(taxProfiles, funcProfiles, indexChannel)
    }
    else {
      throw new IllegalArgumentException("Unsupported params.mode '${params.mode}'. Choose from: build, profile, merge, all.")
    }
}
