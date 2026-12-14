# tethys-nf

`tethys-nf` is a Nextflow DSL2 pipeline for **custom, genome-resolved taxonomic and functional profiling** of short-read metagenomes.

## Overview

Most off-the-shelf metagenomic profilers either rely on a fixed global reference database (missing study-specific MAGs, uncultured strains, and non-human microbiomes) or separate taxonomy from function so you cannot trace which genomes or species carry which KEGG Orthologs (KOs) and metabolic pathways. Conversely, collapsing a custom genome collection down to a single representative genome per species discards strain-level accessory genes.

`tethys-nf` solves both problems from a single reference collection:
- **Custom genome-resolved catalogues:** Build an index from your own assembled genomes (isolate genomes, study MAGs, public catalogues such as GTDB or UHGG, or a mix of public and study-specific genomes).
- **Species clusters without discarding pangenome genes:** `tethys-nf` groups assemblies into **species-level genome clusters (`PSLC-00001`, `PSLC-00002`, …)** with Skani (≥95% ANI, ≥50% aligned fraction), while keeping **every** member genome's genes in the index. All genomes are gene-called (Pyrodigal), KO-annotated (KOfamScan), and indexed together in Salmon (`--keepDuplicates`) alongside their `genome → species cluster` map.
- **Dual-resolution profiling:** For each metagenomic sample, `tethys-nf` reports taxonomic abundance (Sylph), KO/gene abundance & prevalence (Salmon), and KEGG pathway coverage/abundance at **both** the individual genome level and summed to the species-cluster (`genome_clusters`) level, emitting Parquet tables and merged NetCDF (`xarray`) datasets.

---

## Requirements & Installation

- **OS:** Linux or macOS (local runs via Micromamba/Conda or Docker; cloud runs on AWS Batch `linux/amd64`).
- **Java:** Java 17+ (Java 21 recommended; tested with Nextflow `26.04.4`).
- **Nextflow:** `>= 26.04.0` (required for static typing).

### 1. Clone the repository and install Nextflow

```bash
git clone https://github.com/bcpd/tethys-nf.git
cd tethys-nf

export NXF_VER=26.04.4
curl -s https://get.nextflow.io | bash
mkdir -p "$HOME/.local/bin"
mv nextflow "$HOME/.local/bin/"
export PATH="$HOME/.local/bin:$PATH"
nextflow -version
```

<details>
<summary>Linux system packages (Ubuntu/Debian or Fedora/RHEL/Rocky)</summary>

**Ubuntu / Debian:**
```bash
sudo apt-get update
sudo apt-get install -y curl wget git unzip pigz default-jre docker.io
sudo systemctl enable --now docker
sudo usermod -aG docker "$USER"   # log out and back in afterward
```

**Fedora / RHEL / Rocky Linux:**
```bash
sudo dnf install -y curl wget git unzip pigz java-17-openjdk docker
sudo systemctl enable --now docker
sudo usermod -aG docker "$USER"
```
</details>

### 2. Choose an execution backend

#### Option A — Micromamba / Conda (`-profile conda,linux` or `-profile conda,mac`)
Install Micromamba; Nextflow automatically creates per-process environments from `envs/build.yml`, `envs/tethys.yml`, and `envs/checkm2.yml`:

```bash
curl -Ls https://micro.mamba.pm/install.sh | bash
source ~/.bashrc
micromamba --version
```

*(Optional: pre-install environments manually with `micromamba install -f envs/<name>.yml -y`, or lock them with `conda-lock lock --kind micromamba --file envs/build.yml --file envs/tethys.yml --file envs/checkm2.yml`.)*

#### Option B — Local Docker (`-profile docker,linux` or `-profile docker,mac`)
Build the pipeline images locally:

```bash
docker build -f docker/Dockerfile.build  -t tethys-nf-build:latest  .
docker build -f docker/Dockerfile.tethys -t tethys-nf-tethys:latest .
```

> **Note on CheckM2:** `envs/checkm2.yml` currently pins `checkm2==1.0.1` (`scikit-learn==0.23.2`), which fails to build from source under modern Python 3.9/setuptools. Use `--skip_checkm2 true` unless you already have a working CheckM2 environment or prebuilt `tethys-nf-checkm2:latest` image.

---

## Workflow Modes & Pipeline Stages

**Stages:** Skani clustering → Pyrodigal gene calling → KOfamScan (or PyKOfamSearch) KO annotation → optional CheckM2 QC → Tethys index (Salmon + Sylph) → Sylph taxonomic + Salmon functional profiling → merged Parquet & NetCDF outputs.

| Mode (`--mode`) | What it does |
| --- | --- |
| `all` *(default)* | Build a Tethys index from `--genomes_dir`, profile `--samplesheet`, and merge outputs |
| `build` | Build a reusable Tethys index (`${outdir}/build/tethys/index`) from `--genomes_dir` |
| `profile` | Profile `--samplesheet` against an existing `--index_dir` (skips clustering/annotation) and merge outputs |
| `merge` | Rebuild merged NetCDF files under `${outdir}/artifacts/` from existing sample profile tables |

---

## Choosing and Preparing Genomes

`tethys-nf` is **strictly reference-based** and does **not** ship a default global genome database. Reads are not assembled or translated de novo: `PROFILE_TAX` (Sylph) detects only genomes present in your index (`--estimate-unknown` accounts for unmapped reads in `Sequence_abundance`), and `PROFILE_FUNC` (Salmon) quantifies only KO-annotated CDSs extracted from `--genomes_dir`. Any organism or gene absent from the index goes unmapped.

You either build an index once from a genome directory (`--mode build` or `--mode all`), or profile reads against an index that was already built (`--mode profile --index_dir`).

### How genome choice interacts with pangenome profiling
- **One representative per species (e.g., a subset of GTDB species representatives):** Each genome forms its own single-member cluster (`PSLC-#####`). You get species-level taxonomic and core functional profiling, without intraspecific accessory genes.
- **Multiple strains per species (pangenome profiling):** Include multiple conspecific isolates or MAGs (e.g., 95%–99% ANI), or combine a public backbone (such as GTDB or UHGG representatives) with your own study MAGs. Skani automatically groups conspecific genomes into shared `PSLC-#####` clusters while retaining every member's annotated CDSs in the Salmon index—so strain-level accessory genes are quantified per genome and summed into species-level totals in the `genome_clusters` tables.
- **Large, redundant MAG collections:** Because every genome in `--genomes_dir` goes through Pyrodigal, KOfamScan, and Salmon indexing, **dereplicate near-identical MAGs (e.g., ≥99% ANI with `dRep` or `skani`) first** if you have thousands of redundant bins. That keeps annotation time and index size practical while preserving strain-level pangenome diversity.
- **Starting from a generalist database like GTDB (two-stage workflow):** Do **not** pass all of GTDB (~143k–200k species representatives) directly to `--mode build`, as annotating every genome with KOfamScan is impractical. Instead:
  1. Screen your cohort's reads against Sylph's prebuilt full-GTDB `.syldb` sketch (seconds per sample) to identify which species are actually present across your dataset (typically 50–1,500 species).
  2. Retrieve only those detected GTDB genomes (optionally adding conspecific strains for pangenome coverage and/or your own study MAGs), and pass that cohort-specific folder to `tethys-nf --mode build` (or `--mode all`).
  *(Alternatively, start from a compact biome-specific catalogue such as UHGG/MGnify gut genomes, NCBI RefSeq assemblies as in [TUTORIAL.md](TUTORIAL.md), or a prebuilt index shared by a collaborator.)*

### Input formatting rules (`--genomes_dir`)
1. **Uncompressed FASTA only:** Place assemblies anywhere inside `--genomes_dir` (subdirectories are discovered recursively) as uncompressed `.fna`, `.fa`, or `.fasta` files (decompress `.gz` files first).
2. **Unique filenames:** Every genome must have a unique filename across the entire `--genomes_dir` tree; the filename stem becomes `id_genome`.
3. **Zero-KO genomes:** Assemblies with no KOfam hits are excluded from the index and listed in `build/tethys/preprocess/genomes_excluded.list`.
4. **Short-read prep:** For host-associated metagenomes (e.g., stool), quality-trim and remove host reads before profiling.

> **Planned for v1.1:** Automated Sylph-against-GTDB cohort pre-filtering, direct ingestion of pre-annotated genome collections (such as EBI MGnify biome catalogues, bypassing Pyrodigal and KOfamScan), an `eggNOG-mapper` annotation backend, and replacing CheckM2 with CheckM 1.4+.

---

## Reference Databases

When running `--mode build` or `--mode all`, point `--kofam_db` and `--pathway_db` to wherever you store these files (a local folder such as `./databases/`, a shared cluster folder, or an S3 folder on AWS):

1. **KOfam (`--kofam_db`, required for `build`/`all`):** HMM profiles and `ko_list` used by KOfamScan for KO annotation.
   - Download once into a reusable folder:
     ```bash
     python3 bin/tethys-download-kofam-db.py --output_directory ./databases/kofam
     ```
     *(Or download `profiles.tar.gz` and `ko_list.gz` directly from [GenomeNet KOfam](https://www.genome.jp/ftp/db/kofam/). If `--kofam_db` is omitted locally, Nextflow downloads it into `./databases/kofam`.)*
   - `kofamscan` is the default annotation backend; pass `--annotation_backend pykofamsearch` only if your installed PyKOfamSearch version matches your `ko_list` columns.
2. **KEGG pathway definitions (`--pathway_db`, recommended for `build`/`all`):** The ~1–5 MB `database.pkl.gz` file used by `kegg_pathway_profiler` to map KOs to KEGG pathways.
   - Download `data/database.pkl.gz` from [`jolespin/kegg_pathway_profiler`](https://github.com/jolespin/kegg_pathway_profiler), or generate it once inside the `tethys` environment:
     ```bash
     build-pathway-database.py -d ./databases/kegg/database.pkl.gz --ebi latest
     ```
   - `database.pkl.gz` is **not** bundled in the Docker image, so pass `--pathway_db` explicitly for offline and reproducible builds.
3. **CheckM2 (`--checkm2_db`, optional):** Only needed if `--skip_checkm2 false` (local fallback: `$CHECKM2DB`).
4. **Sylph genome sketch:** Built automatically during `build` at `build/tethys/index/database/genomes.syldb`—no separate download needed.

*(Tip: copy `conf/local.config.example` to `conf/local.config` to save default database paths for your machine; Nextflow auto-loads `conf/local.config` from your launch directory when present.)*

---

## Quickstart

### 1. Build an index once (`--mode build`)

```bash
nextflow run . -profile docker,linux -resume \
  --mode build \
  --genomes_dir /path/to/your_genomes \
  --kofam_db ./databases/kofam \
  --pathway_db ./databases/kegg/database.pkl.gz \
  --skip_checkm2 true \
  --outdir ./my_catalog
```

This creates a **prebuilt Tethys index** at **`./my_catalog/build/tethys/index/`** containing the Salmon CDS index (`salmon_index/`), the Sylph genome sketch (`database/genomes.syldb`), gene/genome/cluster metadata (`database/*.pkl.gz`), and `config.json`.

### 2. Profile samples against a prebuilt index (`--mode profile`)

A **prebuilt index** is the `build/tethys/index/` folder produced by Step 1 (or by `--mode all`), or shared by a collaborator. Reusing it via `--index_dir` skips clustering, gene calling, and KOfamScan completely:

```bash
nextflow run . -profile docker,linux -resume \
  --mode profile \
  --samplesheet /path/to/samplesheet.csv \
  --index_dir ./my_catalog/build/tethys/index \
  --outdir ./cohort_results
```

### 3. Build + profile + merge in one run (`--mode all`)

```bash
nextflow run . -profile docker,linux -resume \
  --mode all \
  --genomes_dir /path/to/your_genomes \
  --samplesheet /path/to/samplesheet.csv \
  --kofam_db ./databases/kofam \
  --pathway_db ./databases/kegg/database.pkl.gz \
  --skip_checkm2 true \
  --outdir ./results
```

### 4. Re-merge existing profile outputs (`--mode merge`)

```bash
nextflow run . -profile docker,linux \
  --mode merge \
  --index_dir ./my_catalog/build/tethys/index \
  --outdir ./cohort_results
```

> On macOS, swap `linux` for `mac` (`-profile docker,mac` or `-profile conda,mac`). Use `conda` instead of `docker` for Micromamba execution.

---

## Samplesheet & Core Parameters

Provide paired-end reads via a CSV samplesheet with header `sample_id,fastq_1,fastq_2` (paths may be absolute, relative to the launch directory or samplesheet, or `s3://` URIs on AWS Batch):
- Each row must have a unique `sample_id` and two distinct mate files.
- Sample IDs may contain spaces or dots, but no path separators or glob characters.
- Legacy `--reads "/path/*_{R1,R2}.fastq.gz"` remains supported, though `--samplesheet` is preferred.

| Parameter | Default | Description |
| --- | --- | --- |
| `--mode` | `all` | `all`, `build`, `profile`, or `merge` |
| `--genomes_dir` | `null` | Folder of uncompressed `.fna`/`.fa`/`.fasta` assemblies (searched recursively) |
| `--samplesheet` | `null` | CSV manifest (`sample_id,fastq_1,fastq_2`) |
| `--index_dir` | `null` | Path to a prebuilt `build/tethys/index` folder (required for `--mode profile`) |
| `--outdir` | `results` | Output directory or `s3://` folder |
| `--kofam_db` | `null` | Local KOfam folder (or S3 folder holding `profiles.tar.gz` + `ko_list` on AWS) |
| `--pathway_db` | `null` | Path or `s3://` URI to `database.pkl.gz` |
| `--skip_checkm2` | `false` | Set `true` to skip CheckM2 (required on AWS Batch v1) |
| `--checkm2_db` | `null` | Local CheckM2 DB directory or `.dmnd` file |
| `--annotation_backend` | `kofamscan` | `kofamscan` *(default)* or `pykofamsearch` |
| `--threads` | `8` | Default CPU threads per multi-threaded process |
| `--kofam_cpus` | `min(2, threads)` | Per-task CPUs for `KOFAM_SCAN` |

---

## Running on AWS Batch

`tethys-nf` includes an `-profile awsbatch` setup for running on AWS with S3 storage, `-resume`, and automatic server shutdown when idle (requires `--skip_checkm2 true` in v1).

See the **[AWS Batch Guide](docs/aws_batch.md)** for step-by-step setup, running, and cleanup instructions.

---

## Tutorial & Example Dataset

- **Full walkthrough:** [TUTORIAL.md](TUTORIAL.md) covers installation, downloading the human gut mock community (`PRJNA747117`), running via Micromamba or Docker, and an optional real-stool extension.
- **Minimal example:** Follow [examples/README.md](examples/README.md) to populate `examples/mini/`, then run:

```bash
nextflow run . -profile conda,linux -resume \
  --mode all \
  --genomes_dir examples/mini/genomes \
  --samplesheet examples/mini/samplesheet.csv \
  --outdir ./results-mini \
  --skip_checkm2 true \
  -with-report examples/mini/report.html
```

---

## Outputs

```text
${outdir}/
├── build/
│   ├── clusters/        # genome_clusters.tsv (PSLC-#####), representatives.tsv
│   ├── prodigal/        # *.faa, *.ffn, *.gff per genome
│   ├── kofam/           # *.kofam.tsv per genome
│   ├── checkm2/         # quality_report.tsv (when --skip_checkm2 false)
│   └── tethys/          # annotations.tsv.gz, manifest.tsv, preprocess/, index/
├── profile/
│   ├── tax/<sample_id>/output/
│   │   ├── sylph_profile.tsv.gz
│   │   ├── taxonomic_abundance.{genomes,genome_clusters}.parquet
│   │   └── sequence_abundance.{genomes,genome_clusters}.parquet
│   └── func/<sample_id>/output/
│       ├── gene_abundances.genomes.{number_of_reads,tpm}.parquet
│       ├── feature_abundances.{genomes,genome_clusters}.{number_of_reads,tpm}.parquet
│       ├── feature_prevalence{,-binary,-ratio}.{genomes,genome_clusters}.parquet
│       └── pathway_abundances.{genomes,genome_clusters}.{number_of_reads,tpm,coverage}.parquet
└── artifacts/
    ├── taxonomic_abundance.{genomes,genome_clusters}.nc
    ├── feature.{genomes,genome_clusters}.nc
    └── pathway.{genomes,genome_clusters}.nc
```

---

## Testing & Troubleshooting

### Running the test suite
Activate a Python environment containing `pandas`, `pyarrow`, `xarray`, `h5netcdf`, `tqdm`, `pyexeggutor`, and `kegg-pathway-profiler==2024.10.16` so `python` on `PATH` resolves to that environment, then run:

```bash
python -m unittest discover -s tests -v
```

*(Live AWS Batch and golden-directory equivalence tests in `tests/test_aws_portability.py` stay skipped unless their environment variables are set.)*

### Troubleshooting
- **Shared clusters:** Download KOfam once (`python3 bin/tethys-download-kofam-db.py`) into a shared folder and point `--kofam_db` (or `conf/local.config`) there instead of downloading inside jobs.
- **Custom tool binaries:** `tethys-index` and the profilers find `salmon`, `samtools`, and `sylph` on `PATH`; override with `--salmon_executable`, `--samtools_executable`, or `--sylph_executable` if needed.
- **Apple Silicon vs. native `x86_64`:** Running `linux/amd64` Docker images under macOS emulation can cause small (~0.1%) containment shifts in `sylph 0.7.0` paired-end sketching compared to native `x86_64` Linux/AWS machines (documented in [`docs/aws_migration/05_validation_report.md`](docs/aws_migration/05_validation_report.md)).
