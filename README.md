# tethys-nf

[![CI](https://github.com/bcpd/tethys-nf/actions/workflows/ci.yml/badge.svg)](https://github.com/bcpd/tethys-nf/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/bcpd/tethys-nf)](https://github.com/bcpd/tethys-nf/releases)
[![License](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE)

`tethys-nf` is a Nextflow DSL2 pipeline for genome-resolved taxonomic and functional profiling of paired-end metagenomes. Given a set of microbial genomes—isolate assemblies, study MAGs, pre-annotated EBI MGnify genomes, or genomes selected from GTDB using your reads—it builds a reusable reference index and estimates taxonomic and sequence abundances (`Sylph`), per-genome gene and KEGG Ortholog (KO) abundances (`Salmon`), KO detection, and KEGG metabolic pathway abundances and coverages (`kegg-pathways-completeness`) at both the individual-genome and species-cluster levels.

Adapted in part from [Leviathan](https://github.com/jolespin/leviathan/tree/ecb9f2c) (Apache-2.0; [Espinoza et al., *mSystems*](https://doi.org/10.1128/msystems.00970-26)). Building on that analytical foundation, `tethys-nf` packages reference construction, species clustering, lossless exact protein deduplication, pre-annotated EBI MGnify and read-guided GTDB catalogue integration, full-CDS Salmon indexing, plain-text EMBL-EBI pathway scoring, and verified index/merge provenance into one reproducible Nextflow DSL2 workflow. See [CHANGELOG.md](CHANGELOG.md) for release notes and [TUTORIAL.md](TUTORIAL.md) for a step-by-step walkthrough on a human gut mock community (`PRJNA747117`).

## Installation

`tethys-nf` runs on Linux and macOS (native Linux `x86_64` is the primary supported platform).

### Recommended: Single Micromamba / Conda environment
The unified [environment.yml](environment.yml) includes Nextflow (`>= 26.04.0`), Java, and every core build and profiling tool (`Pyrodigal`, `Skani`, `KOfamScan`, `Salmon`, `Sylph`, `samtools`, and EMBL-EBI `kegg-pathways-completeness==1.4.4`):

```bash
git clone https://github.com/bcpd/tethys-nf.git
cd tethys-nf

# Linux x86_64 (and Intel macOS):
micromamba create -y -n tethys-nf -f environment.yml
# Apple Silicon macOS (uses Rosetta 2 osx-64 Bioconda builds):
# micromamba create -y -n tethys-nf --platform osx-64 -f environment.yml

micromamba activate tethys-nf
```

Once activated, run `nextflow run .` directly—no `-profile conda` flag or per-step `.conda/` environment rebuilds are needed.

<details>
<summary>Alternative backends: per-step Conda (for eggNOG / CheckM2) or Docker</summary>

- **Per-step Micromamba / Conda (`-profile conda,linux` or `-profile conda,mac`):** Nextflow builds isolated per-step environments automatically under `.conda/` from `envs/*.yml` (needed if you use `--annotation_backend eggnog`, `--protein_clustering_mode linclust`, or `--skip_checkm2 false` without Docker). Install Nextflow `>= 26.04.0` (tested on `26.04.4`) and Micromamba:
  ```bash
  export NXF_VER=26.04.4
  curl -s https://get.nextflow.io | bash
  mkdir -p "$HOME/.local/bin" && mv nextflow "$HOME/.local/bin/"
  export PATH="$HOME/.local/bin:$PATH"
  curl -Ls https://micro.mamba.pm/install.sh | bash
  # On Apple Silicon macOS, export MAMBA_PLATFORM=osx-64 before running -profile conda,mac
  ```
- **Docker (`-profile docker,linux` or `-profile docker,mac`):** Build the local images (allocate ≥16 GB RAM to Docker, or 64 GB for `--eggnog_dbmem true`):
  ```bash
  docker build -f docker/Dockerfile.build  -t tethys-nf-build:latest  .
  docker build -f docker/Dockerfile.tethys -t tethys-nf-tethys:latest .
  # Optional: only needed for --annotation_backend eggnog or MMseqs2 linclust
  docker build -f docker/Dockerfile.eggnog -t tethys-nf-eggnog:latest .
  ```
- **CheckM2 note:** `envs/checkm2.yml` pins `checkm2==1.0.1` (`scikit-learn==0.23.2`), which fails to build from source under modern Python 3.9/setuptools. Pass `--skip_checkm2 true` unless you already have a working CheckM2 environment or prebuilt `tethys-nf-checkm2:latest` image.
</details>

## Quickstart

Most workflows fall into one of four patterns below. With `micromamba activate tethys-nf`, run `nextflow run .` directly (or add `-profile conda,linux` / `-profile docker,linux` if using per-step Conda or Docker); `-resume` skips completed steps on reruns.

### 1. Run everything from your own genomes (`--mode all`)
Build an index from a folder of isolate assemblies or MAGs (`.fna`/`.fa`/`.fasta`), profile every sample in your samplesheet, and merge the cohort into NetCDF datasets:

```bash
nextflow run . -resume \
  --mode all \
  --genomes_dir /path/to/genomes \
  --samplesheet /path/to/samplesheet.csv \
  --kofam_db "$PWD/databases/kofam" \
  --pathway_db packaged \
  --skip_checkm2 true \
  --outdir ./results
```

### 2. Speed up redundant genome sets (many strains or conspecific MAGs)
Add lossless exact protein deduplication so identical proteins are annotated only once by `KOfamScan` while keeping full per-genome resolution:

```bash
nextflow run . -resume \
  --mode all \
  --genomes_dir /path/to/genomes \
  --samplesheet /path/to/samplesheet.csv \
  --kofam_db "$PWD/databases/kofam" \
  --cluster_proteins true \
  --protein_clustering_mode exact \
  --pathway_db packaged \
  --skip_checkm2 true \
  --outdir ./results
```

### 3. Profile new samples against an index you already built (`--mode profile`)
Skip gene calling, annotation, and indexing by reusing a previously built `build/tethys/index` directory:

```bash
nextflow run . -resume \
  --mode profile \
  --index_dir ./results/build/tethys/index \
  --samplesheet /path/to/new_samplesheet.csv \
  --outdir ./new_cohort_results
```

### 4. Profile against pre-annotated EBI MGnify genomes *(experimental)*
Skip `Pyrodigal` and `KOfamScan` (no KOfam database needed) by listing one or more EBI MGnify catalogues with `--mgnify_catalogues` (downloaded and cached automatically), or point to local files with `--mgnify_dir` / `--mgnify_manifest`:

```bash
nextflow run . -resume \
  --mode all \
  --mgnify_catalogues human-skin-v1-0,human-skin-eukaryotes-v1-0 \
  --samplesheet /path/to/samplesheet.csv \
  --pathway_db packaged \
  --skip_checkm2 true \
  --outdir ./results_mgnify
```

You can store machine-specific database paths once by copying `conf/local.config.example` to `conf/local.config` (keep local paths out of `conf/local.config` when using `-profile awsbatch`, and avoid setting `params.gtdb_syldb` globally since it only applies to `build` and `all`).

The sections below walk through the inputs, each pipeline stage, scaling options (including `eggNOG-mapper`, MGnify manifests, and read-guided GTDB pre-filtering), and the output files.

## 1. Prepare inputs and databases

### Genomes (`--genomes_dir`)
Place uncompressed assemblies (`.fna`, `.fa`, or `.fasta`) in a directory (subdirectories are searched recursively). Every genome must have a unique filename and stem, and every CDS ID must be unique. By default (`--index_all_cds true`), every genome with ≥1 predicted CDS is retained in the index (only 0-CDS assemblies are excluded into `build/tethys/preprocess/genomes_excluded.list`); passing `--index_all_cds false` restores `v1.1` behavior where zero-KO genomes are excluded. Note that pathway-enabled workflow builds still require at least one KO overlapping `--pathway_db` across the catalogue as a whole.

### Paired-end reads (`--samplesheet`)
Provide a CSV with header `sample_id,fastq_1,fastq_2` (quality-trim and remove host reads beforehand; `.fastq.gz` / `.fq.gz` are expected):

```csv
sample_id,fastq_1,fastq_2
stool_01,reads/stool_01_R1.fastq.gz,reads/stool_01_R2.fastq.gz
stool_02,reads/stool_02_R1.fastq.gz,reads/stool_02_R2.fastq.gz
```

Paths resolve relative to the launch directory first, then the samplesheet directory. Spaces and dots are allowed in `sample_id`; avoid path separators, glob characters, or the prefix `sample=`. The older `--reads "/path/*_{R1,R2}.fastq.gz"` glob remains supported (mutually exclusive with `--samplesheet`).

### Reference databases
- **KOfam (`--kofam_db`):** Required for the default `kofamscan` (and `pykofamsearch`) backends. Download once into a shared directory:
  ```bash
  python3 bin/tethys-download-kofam-db.py --outdir "$PWD/databases/kofam"
  ```
  Explicit `--kofam_db` directories are validated read-only (requiring a `ko_list` with a `knum` header and at least 500 `.hmm` profiles under `profiles/`, sampled with `hmmstat`). Omitting `--kofam_db` on local runs downloads KOfam into `${projectDir}/databases/kofam`.
- **KEGG pathway definitions (`--pathway_db`):** Required for `build` and `all`. Pass `--pathway_db packaged` to use the 573 plain-text KEGG module definitions bundled with EMBL-EBI `kegg-pathways-completeness==1.4.4`, or pass a local `modules_table.tsv` (columns: `module`, `definition`, `name`, `class`) with optional `--pathway_db_sha256 <64-hex>`. Binary pickle files (`database.pkl.gz`) are rejected on local runs, and online KEGG downloads are disabled. Verify Kanehisa Laboratories' KEGG licensing terms before redistributing built images or pathway-enabled indexes (see [NOTICE](NOTICE)).
- **CheckM2 (`--checkm2_db`, optional):** Only used when `--skip_checkm2 false`. Expects `CheckM2_database/*.dmnd` (falls back to `$CHECKM2DB`, then `${projectDir}/databases/checkm2`; attempts download if `.dmnd` is absent, which fails under read-only Docker mounts).

## 2. Build the index (`--mode build`)

```bash
nextflow run . -profile conda,linux -resume \
  --mode build \
  --genomes_dir /path/to/genomes \
  --kofam_db "$PWD/databases/kofam" \
  --pathway_db packaged \
  --skip_checkm2 true \
  --outdir ./my_catalog
```

Building runs four steps and writes a reusable index to `my_catalog/build/tethys/index/` (budget ≥16 GB RAM):

1. **Gene calling (`Pyrodigal`):** Predicts coding sequences (`.ffn`, `.faa`, `.gff`) for each assembly.
2. **Species clustering (`Skani`):** Clusters closely related genomes into connected components (`PSLC-00001`, `PSLC-00002`, …) where each edge clears ≥95% ANI and `max(AF_ref, AF_query) ≥ 50%` aligned fraction.
3. **Functional annotation (`KOfamScan`):** Assigns KEGG Orthologs (KOs) to predicted proteins.
4. **Unified indexing (`Salmon` + `Sylph`):** By default (`--index_all_cds true`), indexes **all** predicted CDSs from every retained genome in `Salmon` (`--keepDuplicates`, preserving pangenome copies without resolving reads that map ambiguously across identical copies) and sketches every retained whole-genome assembly in `Sylph` (`database/genomes.syldb`). Unannotated CDSs are indexed as **competing quantifiable CDS targets** (not Salmon's `--decoys` background mode): reads from unannotated genes can map to their own CDSs rather than nearest KO-annotated relatives, and `TPM` is normalized across the full coding metagenome instead of KO-annotated CDSs alone. Because competing copies remain quantified targets, identical annotated and unannotated copies still split ambiguous reads during Salmon EM, and redistributing reads across competing targets can affect low-abundance KO detection and coverage (pass `--index_all_cds false` for `v1.1` KO-only indexing).

Each built index records `config.json` (annotation and pathway provenance) and `md5hashes.json` (relative MD5 checksums covering `config.json`, `database/*`, and all `salmon_index/*` files, excluding mutable `logs/` and `tmp/`). Because paths are index-relative, you can move the index directory anywhere and still verify it—optionally pinning its SHA-256 with `--index_manifest_sha256`. Standalone `bin/tethys-index.py --update_with_genomes` stages updates and restores the original index if a step fails.

## 3. Profile samples (`--mode profile`)

```bash
nextflow run . -profile conda,linux -resume \
  --mode profile \
  --samplesheet /path/to/samplesheet.csv \
  --index_dir ./my_catalog/build/tethys/index \
  --outdir ./cohort_results
```

Each sample is profiled along two independent branches and then merged automatically:

- **Taxonomic profiling (`Sylph`):** Estimates `taxonomic_abundance` and `sequence_abundance` against retained whole-genome assemblies, reported per genome and summed per species cluster.
- **Functional profiling (`Salmon` + EMBL-EBI `kegg-pathways-completeness==1.4.4`):**
  - Quantifies gene read counts and TPMs against all indexed CDSs (all predicted CDSs by default via `--index_all_cds true`, or KO-annotated CDSs only with `--index_all_cds false`) and aggregates KO-annotated CDSs to KOs (splitting per-gene counts across a gene's KOs by default). Unannotated CDSs remain in `gene_abundances.genomes.*.parquet` and are skipped during KO/pathway aggregation.
  - Calls a KO present when estimated reads `> 0`. Fractional Salmon EM assignments across ambiguous references can inflate low-abundance KO detection; pass `--salmon_include_mappings true` (with `--salmon_alignment_format sam|bam|sorted.bam`) to retain alignments for inspection.
  - Because `Sylph` profiles whole genomes and `Salmon` profiles indexed CDSs independently, a functional hit does not require `Sylph` detection of the same genome, and vice versa.
  - Scores KEGG module coverage in `[0.0, 1.0]` directly from plain-text `modules_table.tsv` (zero pathway pickle loading). Multi-subunit complexes (`+`) receive proportional credit (`1/k` per subunit), while optional subunits (`-Kxxxxx`) and unknown steps (`--`) carry weight `0`. At the species-cluster level, `feature_prevalence` counts member genomes with a detected KO (`feature_prevalence-ratio` divides by total indexed genomes in the cluster), and pathway coverage is recomputed on the cluster's KO union.
  - Nested module references are not evaluated recursively: with KO-only inputs, 6 wholly nested super-modules (`M00611`–`M00614`, `M00617`–`M00618`) score `0` and 2 mixed definitions (`M00615`, `M00616`) cap at `0.5`. In packaged EBI `1.4.4`, `M01062` also caps at `0.75` due to an upstream trailing-space parsing quirk.
  - Module abundance sums the abundances of all KOs linked to a module (including shared, optional, and alternative KOs). Module abundances are therefore not additive across modules and should not be interpreted as metabolic activity or flux.

Before profiling begins, both Nextflow and the Python helpers verify the index's `md5hashes.json` across `config.json`, `database/*` (including `genomes.syldb` and `modules_table.tsv`), and all `salmon_index/*` files. Manifest-free legacy indexes are rejected by default unless you explicitly opt in via the standalone `--allow_unverified_legacy_index` CLI flag.

## 4. Merge samples (`--mode merge`)

Merging runs automatically at the end of `all` and `profile`. To rebuild `${outdir}/artifacts/*.nc` from existing tables under `${outdir}/profile/{tax,func}/`:

```bash
nextflow run . -profile conda,linux \
  --mode merge \
  --index_dir ./my_catalog/build/tethys/index \
  --outdir ./cohort_results
```

Local `all` and `profile` runs emit `run_provenance.json` per sample and require matching index digests and cohort membership at merge time (passing `--index_manifest_sha256` also enforces strict provenance in `--mode merge`). Keep separate cohorts or index builds in separate `--outdir` directories.

Merged `feature_prevalence` arrays use signed `int32` (`feature_prevalence-binary` uses `int8` in `{0, 1}`). When running standalone `bin/tethys-merge.py` without `--fillna_with_zeros` (`-z`, a standalone CLI flag not exposed as a Nextflow parameter), missing cells from outer-aligned disjoint samples use CF `_FillValue = -1` (decoding as `NaN` with `mask_and_scale=True` and `-1` with `mask_and_scale=False`) so unobserved coordinates are not conflated with measured zeros. Merged NetCDF files are dense over `(samples, genomes/clusters, features/pathways)`; per-sample Parquet tables remain under `${outdir}/profile/`.

### Outputs

```text
${outdir}/
├── build/
│   ├── prefilter/          # (when --gtdb_syldb) screens, selected accessions, fetched genomes
│   ├── mgnify/             # (when --mgnify_*) staged assemblies, CDSs, eggNOG annotations
│   ├── clusters/           # genome_clusters.tsv (PSLC-#####), representatives.tsv
│   ├── prodigal/           # *.faa, *.ffn, *.gff per de-novo genome
│   ├── protein_clusters/   # (when --cluster_proteins true) representatives.faa, cluster maps
│   ├── kofam/ | eggnog/    # per-genome or clustered KO annotations
│   ├── checkm2/            # (when --skip_checkm2 false) quality_report.tsv
│   └── tethys/
│       ├── annotations.tsv.gz, manifest.tsv, preprocess/
│       └── index/          # salmon_index/, database/{genomes.syldb,modules_table.tsv,*.pkl.gz},
│                           # config.json, md5hashes.json
├── profile/
│   ├── tax/<sample_id>/output/
│   │   ├── sylph_profile.tsv.gz, run_provenance.json
│   │   └── {taxonomic,sequence}_abundance.{genomes,genome_clusters}.parquet
│   └── func/<sample_id>/output/
│       ├── run_provenance.json
│       ├── gene_abundances.genomes.{number_of_reads,tpm}.parquet
│       ├── feature_abundances.{genomes,genome_clusters}.{number_of_reads,tpm}.parquet
│       ├── feature_prevalence{,-binary,-ratio}.{genomes,genome_clusters}.parquet
│       ├── pathway_abundances.{genomes,genome_clusters}{,.coverage}.parquet
│       └── [mapped.{sam,bam,sorted.bam}]
└── artifacts/
    ├── taxonomic_abundance.{genomes,genome_clusters}.nc
    ├── feature.{genomes,genome_clusters}.nc
    └── pathway.{genomes,genome_clusters}.nc
```

Gene-level abundances stay in per-sample Parquet under `profile/func/<sample_id>/output/` and are not expanded into merged NetCDF files.

## 5. Scaling to larger catalogs

### Exact protein deduplication (recommended for redundant catalogs)
Deduplicates identical normalized protein sequences (uppercase, stripping trailing `*` stops and whitespace) before `KOfamScan` and maps KO calls back to every member CDS while keeping full per-genome Salmon resolution:

```bash
nextflow run . -profile conda,linux -resume \
  --mode all \
  --genomes_dir /path/to/study_mags \
  --samplesheet /path/to/samplesheet.csv \
  --kofam_db "$PWD/databases/kofam" \
  --cluster_proteins true \
  --protein_clustering_mode exact \
  --pathway_db packaged \
  --skip_checkm2 true \
  --outdir ./results_exact
```

Verified lossless with zero discrete discrepancies (~2.2× end-to-end speedup on a 16-genome redundant synthetic Linux `x86_64` fixture; see [benchmarks/exact_dedup/README.md](benchmarks/exact_dedup/README.md)).

### Experimental scaling options

The options below are implemented and tested for workflow execution, but have not yet been biologically benchmarked against `KOfamScan` on large real-world cohorts:

- **`eggNOG-mapper` + `MMseqs2 linclust`:** Orthology-based KO calling (`--annotation_backend eggnog --eggnog_db /data/db/eggnog`, validated read-only) with optional approximate protein clustering (`--cluster_proteins true --protein_clustering_mode linclust`; may alter KO calls across paralogs or fragments). Use `--protein_clustering_mode exact` for lossless deduplication with `eggNOG-mapper`.
  ```bash
  nextflow run . -profile docker,linux -resume \
    --mode all \
    --genomes_dir /path/to/study_mags \
    --samplesheet /path/to/samplesheet.csv \
    --annotation_backend eggnog \
    --eggnog_db /data/db/eggnog \
    --cluster_proteins true \
    --pathway_db packaged \
    --skip_checkm2 true \
    --outdir ./results_eggnog
  ```
- **Pre-annotated EBI MGnify genomes (`--mgnify_catalogues`, `--mgnify_dir`, or `--mgnify_manifest`):**
  EBI [MGnify Genomes](https://www.ebi.ac.uk/metagenomics/browse/genomes/) ([FTP](https://ftp.ebi.ac.uk/pub/databases/metagenomics/mgnify_genomes/)) provides biome catalogues (human gut, skin, oral, marine, rumen, etc.) where each **species representative** under `species_catalogue/<prefix>/<MGYG...>/genome/` ships with its assembly (`*.fna[.gz]`), gene calls (`*.gff[.gz]`), proteins (`*.faa[.gz]`), and precomputed eggNOG annotations (`*_eggNOG.tsv[.gz]`). Non-representative genomes under `all_genomes/` do not include `*_eggNOG.tsv`, so pre-annotated ingestion targets species representatives (no `Pyrodigal` or `KOfamScan` step is needed).

  You can supply MGnify genomes in one of three mutually exclusive ways:
  1. **`--mgnify_catalogues <list>` (easiest — automatic download):** Pass a comma-separated list of any EBI MGnify catalogues using catalogue IDs (`human-skin-v1-0,human-skin-eukaryotes-v1-0`), FTP paths (`human-skin/v1.0,human-oral/v1.0.1`), or full official EBI catalogue URLs (`www.ebi.ac.uk`, `ebi.ac.uk`, `ftp.ebi.ac.uk`). `tethys-nf` downloads only the required species-representative files (`*.fna[.gz]`, `*.gff[.gz]`, `*_eggNOG.tsv[.gz]`, plus `*.faa[.gz]` if CheckM2 is enabled), confines all metadata-derived paths inside `--mgnify_cache_dir` (default: `${projectDir}/databases/mgnify`) and staging roots, verifies cached files against their source URL, `Content-Length`, SHA-256 digest, and gzip EOF (local change detection rather than an upstream EBI cryptographic signature), and combines prokaryotic and eukaryotic catalogues automatically.
     ```bash
     nextflow run . -profile docker,linux -resume \
       --mode all \
       --mgnify_catalogues human-skin-v1-0,human-skin-eukaryotes-v1-0 \
       --mgnify_cache_dir /data/cache/mgnify \
       --samplesheet /path/to/samplesheet.csv \
       --pathway_db packaged \
       --skip_checkm2 true \
       --outdir ./results_mgnify
     ```
  2. **`--mgnify_dir <dir>` (pre-downloaded folder):** Point directly at a downloaded `species_catalogue/` tree—or a folder containing multiple prokaryotic and/or eukaryotic catalogues side by side—with matched `<id>.fna[.gz]`, `<id>.gff[.gz]` (or `<id>.ffn[.gz]`), and `<id>_eggNOG.tsv[.gz]` files. `tethys-nf` identifies complete bundles first (preserving valid genome IDs even if they end in `_genes`, `_cds`, or `_metaeuk`) and ignores EBI companion files (`*_rRNAs.fasta*`, `*_tRNAs.fasta*`, `*_pan-genome*`, `*_antismash*`, `*_braker*`, `*_metaeuk*`, `*_dbcan*`, etc.). For GFF3 inputs, multi-exon eukaryotic CDSs are spliced by `Parent=` (using `mRNA`/`transcript` records and KO evidence so distinct prokaryotic CDSs sharing a non-transcript `Parent` are never merged), internal exon phase continuity is validated, nonzero 5' initial phase offsets (`1` or `2`) are trimmed so extracted `.ffn` sequences start in-frame, and rare strictly `<1%` (at `>= 100` KO genes) GFF3-omitted eggNOG KO rows are dropped with a warning (explicit `.ffn` requires 100% KO matching).
  3. **`--mgnify_manifest <file.csv>` (explicit table):** Use a CSV or TSV manifest when you want to select a specific subset of genomes, supply pre-spliced `.ffn[.gz]` CDS files, or attach explicit species/catalogue provenance metadata:

  | Column | Required | Description |
  | --- | --- | --- |
  | `genome_id` | Yes | Unique genome identifier (e.g. `MGYG000514283`) |
  | `assembly` | Yes | Path to genome FASTA (`.fna`/`.fa`/`.fasta`, plain or `.gz`) |
  | `eggnog_tsv` | Yes | Path to eggNOG-mapper TSV (`*_eggNOG.tsv[.gz]`) |
  | `gff` | Either `gff` or `ffn` | Path to GFF3 annotations (`.gff[.gz]`); single-exon prokaryotic and multi-exon eukaryotic (`Parent=`) CDSs are extracted from `assembly` if `ffn` is empty |
  | `ffn` | Either `gff` or `ffn` | Path to nucleotide CDS FASTA (`.ffn[.gz]`); takes precedence over `gff` when both are set |
  | `faa` | Optional | Path to protein FASTA (`.faa[.gz]`; required only if `--skip_checkm2 false`, and must cover every extracted CDS ID) |
  | `mgnify_species_id`, `eggnog_db_version`, `catalog_version` | Optional | Provenance metadata recorded in `index/config.json` |

  Relative paths in the manifest resolve against the manifest file's directory, and staged basenames must be unique across rows:

  ```csv
  genome_id,assembly,eggnog_tsv,gff,ffn,faa,mgnify_species_id,eggnog_db_version,catalog_version
  MGYG000514283,prok/MGYG000514283.fna,prok/MGYG000514283_eggNOG.tsv,prok/MGYG000514283.gff,,,MGYG000514283,5.0.2,human-skin-v1.0
  MGYG000535940,euk/MGYG000535940.fna.gz,euk/MGYG000535940_eggNOG.tsv.gz,euk/MGYG000535940.gff.gz,,,MGYG000535940,5.0.2,human-skin-eukaryotes-v1.0
  ```

  ```bash
  nextflow run . -profile docker,linux -resume \
    --mode all \
    --mgnify_manifest /data/mgnify/mgnify_manifest.csv \
    --samplesheet /path/to/samplesheet.csv \
    --pathway_db packaged \
    --skip_checkm2 true \
    --outdir ./results_mgnify
  ```

  To combine MGnify genomes with your own unannotated assemblies in `--genomes_dir`, add `--annotation_backend eggnog --eggnog_db /data/db/eggnog` so all genomes use consistent eggNOG KO calls (or pass `--allow_mixed_annotations true` to explicitly combine MGnify eggNOG calls with `KOfamScan`).
- **Read-guided Sylph GTDB pre-filtering (`--gtdb_syldb`):** Screens reads against a prebuilt GTDB `.syldb` sketch (`k` in `{21, 31}`), selects detected species (or conspecific strains with `--gtdb_strain_mode conspecific --gtdb_metadata ...`), fetches only those assemblies (from `--gtdb_genomes_dir`, `--gtdb_cache_dir`, or NCBI/HTTP mirror), and indexes them alongside any local or MGnify genomes.
  ```bash
  nextflow run . -profile docker,linux -resume \
    --mode all \
    --gtdb_syldb /data/db/gtdb-r220-c200-dbv1.syldb \
    --gtdb_cache_dir /data/cache/gtdb_genomes \
    --genomes_dir /path/to/study_mags \
    --samplesheet /path/to/samplesheet.csv \
    --annotation_backend eggnog \
    --eggnog_db /data/db/eggnog \
    --cluster_proteins true \
    --pathway_db packaged \
    --skip_checkm2 true \
    --outdir ./results_gtdb_prefilter
  ```
  For offline GTDB retrieval against a pre-provisioned local mirror, add `--gtdb_metadata /data/db/gtdb/metadata_dir --gtdb_genomes_dir /data/db/gtdb/genomes --gtdb_fetch_source local_only` (note that `local_only` disables network genome fetches only; Conda/Docker environments and databases must already be staged). Full GTDB sketches (e.g., r220 `c200`, ~13 GB) may need extra process RAM for `INSPECT_GTDB_SYLDB` and `SYLPH_SCREEN`.

## 6. Legacy AWS Batch (`v1.0.0`)

Legacy `-profile awsbatch` (`linux/amd64`, S3, frozen `database.pkl.gz`, `--skip_checkm2 true`) remains on the frozen **`v1.0.0`** contract. Check out tag `v1.0.0` and use matching frozen `v1.0.0` images—do not mix `v1.1.0` images with legacy pathway pickles. See [docs/aws_batch.md](docs/aws_batch.md).

## Scope, validation & trust boundaries

- **Primary validated stack:** Native Linux `x86_64`, local assemblies (`--genomes_dir`), `KOfamScan` (with or without `--cluster_proteins true --protein_clustering_mode exact`), `Salmon` + `Sylph`, and EMBL-EBI `kegg-pathways-completeness==1.4.4`. Current validation covers automated unit/workflow suites, a clean-environment real-binary smoke test, and the synthetic exact-dedup benchmark; comparative biological accuracy against other profilers on large real-world cohorts has not yet been benchmarked.
- **Trusted-source artifacts:** Pathway definitions are parsed from plain-text `modules_table.tsv` (zero pathway pickle loading). Index pickles (`gene_to_data.pkl.gz`, `genome_to_data.pkl.gz`) are verified by `md5hashes.json` and remain trusted-source artifacts. External annotation databases (KOfam HMMs and eggNOG files/taxonomy pickles) are fingerprinted separately in `index/config.json` (`tethys/annotations.py`) rather than in `md5hashes.json` and also remain trusted-source artifacts.

## Parameters

### Core & compute
| Parameter | Default | Description |
| --- | --- | --- |
| `--mode` | `all` | Workflow mode: `all`, `build`, `profile`, or `merge` |
| `--genomes_dir` | `null` | Directory of uncompressed `.fna`/`.fa`/`.fasta` assemblies (searched recursively) |
| `--samplesheet` | `null` | Paired-end CSV (`sample_id,fastq_1,fastq_2`); mutually exclusive with `--reads` |
| `--reads` | `null` | Deprecated paired-end read glob (e.g. `"/path/*_{R1,R2}.fastq.gz"`); mutually exclusive with `--samplesheet` |
| `--index_dir` | `null` | Prebuilt `build/tethys/index` directory (required for `profile`, optional for `merge`) |
| `--outdir` | `results` | Output root directory or `s3://` prefix |
| `--threads` | `8` | Default CPU threads for multi-threaded processes (`>= 1`) |
| `--pathway_db` | `null` | Required on `build`/`all`: local EBI `modules_table.tsv` (or directory), or `'packaged'` (`s3://` pickle URI on legacy `awsbatch`) |
| `--pathway_db_sha256` | `null` | Optional 64-hex SHA-256 digest of `--pathway_db` verified before parsing |
| `--index_manifest_sha256` | `null` | Optional 64-hex SHA-256 of `index/md5hashes.json` verified across scientific artifacts in `profile` / `merge` (also enables strict merge provenance in `merge`) |
| `--salmon_include_mappings` | `false` | Retain and publish Salmon alignments (`mapped.<fmt>`) under `profile/func/<sample_id>/output/` |
| `--salmon_alignment_format` | `sam` | Alignment format when `--salmon_include_mappings true`: `sam`, `bam`, or `sorted.bam` (`samtools` required for `bam`/`sorted.bam`) |
| `--skip_checkm2` | `false` | Skip CheckM2 QC (required on `-profile awsbatch`) |
| `--checkm2_db` | `null` | Local CheckM2 DB root containing `CheckM2_database/*.dmnd` (fallback: `$CHECKM2DB`, then `${projectDir}/databases/checkm2`) |

<details>
<summary>Annotation, protein clustering &amp; provenance parameters</summary>

| Parameter | Default | Description |
| --- | --- | --- |
| `--annotation_backend` | `kofamscan` | `kofamscan`, `pykofamsearch`, or `eggnog` |
| `--kofam_db` | `null` | Local KOfam directory (validated read-only; omit locally to auto-provision `${projectDir}/databases/kofam`) or S3 prefix on AWS |
| `--kofam_cpus` | `null` | Per-task CPUs for `KOFAM_SCAN` (`0` or `null` uses `threads` when `--cluster_proteins true` and `--annotation_chunk_size 0`, else `min(2, threads)`) |
| `--eggnog_db` | `null` | Local eggNOG-mapper v2 DB directory (required when de-novo genomes use `--annotation_backend eggnog`) |
| `--eggnog_mode` | `diamond` | `emapper.py` search mode: `diamond` or `mmseqs` |
| `--eggnog_cpus` | `null` | Per-task CPUs for `EGGNOG_MAPPER` (`>= 1`; default `threads` when clustered, else `min(4, threads)`) |
| `--eggnog_dbmem` | `false` | Pass `--dbmem` to `emapper.py` (loads `eggnog.db` into RAM; `maxForks = 1`, 64 GB memory) |
| `--eggnog_extra_args` | `''` | Optional allowlisted `emapper.py` flags (use `=` syntax, e.g. `--eggnog_extra_args="--sensmode fast"`) |
| `--cluster_proteins` | `false` | Cluster or deduplicate de-novo proteins before annotation and propagate KOs back to all member CDSs |
| `--protein_clustering_mode` | `linclust` | `linclust` (`MMseqs2`) or `exact` (lossless deduplication of identical normalized AA sequences) |
| `--mmseqs_min_seq_id` | `0.90` | MMseqs2 `linclust` `--min-seq-id` in `(0, 1]` |
| `--mmseqs_cov` | `0.80` | MMseqs2 `linclust` `-c` alignment coverage in `(0, 1]` |
| `--mmseqs_cov_mode` | `0` | MMseqs2 `linclust` `--cov-mode` (`0` bidirectional, `1` target, `2` query) |
| `--annotation_chunk_size` | `0` | Split clustered representative `.faa` into chunks of N proteins (`0` = single chunk) |
| `--record_annotation_provenance` | `true` | Record `annotation_backend` and DB version/checksum in `index/config.json` (always off on `awsbatch`) |
| `--index_all_cds` | `true` | Index all predicted CDSs in Salmon as competing quantifiable targets (normalizing TPM across the full coding metagenome); set `false` for `v1.1` KO-annotated-only indexing |
| `--full_db_checksum` | `false` | Compute full-file SHA-256 on large DB files and Nextflow `-resume` input trees instead of fast size/mtime sampling |

</details>

<details>
<summary>EBI MGnify &amp; GTDB pre-filter parameters (experimental)</summary>

| Parameter | Default | Description |
| --- | --- | --- |
| `--mgnify_manifest` | `null` | Explicit MGnify CSV/TSV manifest (mutually exclusive with `--mgnify_dir` and `--mgnify_catalogues`) |
| `--mgnify_dir` | `null` | Flat or nested EBI FTP directory of MGnify genome bundles |
| `--mgnify_catalogues` | `null` | Comma-separated EBI MGnify catalogues to download automatically (e.g. `human-skin-v1-0,human-skin-eukaryotes-v1-0` or `human-skin/v1.0,human-oral/v1.0.1`) |
| `--mgnify_cache_dir` | `null` | Writable local cache directory for `--mgnify_catalogues` (default: `${projectDir}/databases/mgnify`) |
| `--mgnify_metadata` | `null` | Optional MGnify `genomes-all_metadata.tsv[.gz]` for species provenance |
| `--allow_mixed_annotations` | `false` | Allow combining MGnify (`eggNOG`) with `kofamscan`/`pykofamsearch` de-novo inputs |
| `--gtdb_syldb` | `null` | Prebuilt GTDB `.syldb` sketch for read-guided pre-filtering (`build` or `all` only) |
| `--prefilter_min_ani` | `95.0` | Minimum `Adjusted_ANI` in `[0, 100]` for Sylph GTDB screening |
| `--prefilter_min_kmers` | `50` | Minimum sampled k-mers (`>= 1`) for Sylph screening |
| `--prefilter_min_count_correct` | `3` | Minimum k-mer multiplicity (`>= 1`) for Sylph ANI correction |
| `--prefilter_min_abundance` | `0.0` | Minimum collapsed within-sample `Taxonomic_abundance` (%) in `[0, 100]` |
| `--prefilter_min_samples` | `1` | Minimum distinct samples detecting a species (`>= 1`) |
| `--prefilter_max_species` | `0` | Optional cap on retained species (`0` = unlimited) |
| `--prefilter_sylph_options` | `''` | Optional allowlisted Sylph 0.7.0 `sylph profile` flags (use `=` syntax, e.g. `--prefilter_sylph_options="--no-ci"`) |
| `--prefilter_dedup_policy` | `prefer_local` | Handle overlap with local/MGnify genomes: `prefer_local` or `error` |
| `--gtdb_strain_mode` | `representatives` | Select `representatives` or expand `conspecific` strains |
| `--gtdb_metadata` | `null` | GTDB metadata TSV[.gz] or directory (required for `conspecific` mode and strain-inclusive `.syldb` sketches) |
| `--gtdb_max_strains_per_species` | `5` | Maximum genomes per species in `conspecific` mode (`0` = unlimited) |
| `--gtdb_min_completeness` | `90.0` | Minimum CheckM completeness (%) for non-representative conspecific strains |
| `--gtdb_max_contamination` | `5.0` | Maximum CheckM contamination (%) for non-representative conspecific strains |
| `--gtdb_genomes_dir` | `null` | Local GTDB/NCBI assembly mirror checked before cache/network (required with/without cache for `local_only`) |
| `--gtdb_fetch_source` | `local_then_ncbi` | `local_then_ncbi`, `local_only`, `local_then_mirror`, or `gtdb_ftp` |
| `--gtdb_cache_dir` | `null` | Optional writable local cache for fetched GTDB assemblies (`.fna.gz`) |
| `--gtdb_mirror_url` | `null` | Base `http://` or `https://` URL for per-accession mirrors |
| `--gtdb_checksum_manifest` | `null` | Optional TSV (`accession\tsha256`) verifying decompressed FASTA bytes |
| `--gtdb_fail_on_missing` | `true` | Fail if any selected GTDB accession cannot be fetched (`false` skips missing resources only) |

</details>

## Testing & Troubleshooting

Run the offline unit and workflow test suite (requires `nextflow >= 26.04.0` and the Python dependencies in `envs/tethys.yml`; optional `skani`/`pyfastx` and gated AWS tests skip cleanly if unavailable):

```bash
python -m unittest discover -s tests -v
```

GitHub Actions runs this suite plus a clean-environment Linux `x86_64` real-binary Micromamba smoke test on every push and PR, alongside a manual-trigger (`workflow_dispatch`) exact-dedup benchmark. See [examples/README.md](examples/README.md) for a minimal runnable layout.

- **Shared HPC clusters:** Download KOfam once (`python3 bin/tethys-download-kofam-db.py --outdir /shared/kofam`) and pass `--kofam_db /shared/kofam` so jobs never download databases.
- **Flags starting with `--` inside string parameters:** Use `=` syntax so Nextflow does not parse the inner flag, e.g. `--prefilter_sylph_options="--no-ci"` or `--eggnog_extra_args="--sensmode fast"`.
- **Custom binaries in standalone scripts:** `bin/tethys-index.py`, `bin/tethys-profile-taxonomy.py`, and `bin/tethys-profile-pathway.py` accept `--salmon_executable`, `--samtools_executable`, and `--sylph_executable` (Python CLI flags, not Nextflow parameters).
- **Apple Silicon vs. Linux `x86_64`:** Running `linux/amd64` Docker images under macOS emulation can introduce small shifts in `sylph 0.7.0` paired-end sketching; use native Linux `x86_64` for production profiling.

## License & Support

Licensed under the [Apache License 2.0](LICENSE) (see [NOTICE](NOTICE) for third-party attributions and KEGG data licensing terms). Report bugs, dependency issues, or security concerns via [GitHub Issues](https://github.com/bcpd/tethys-nf/issues).
