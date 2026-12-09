# Shotgun metagenomics pipeline (TRUBA)

Slurm pipeline for paired-end shotgun metagenomes on TÜBİTAK TRUBA, from raw reads to
taxonomic and functional profiles (assembly-free) and to quality-checked, classified
genomes (MAGs) with antibiotic resistance genes (assembly-based).
It follows the steps of [Hilal-chi/Metagenomic_repo](https://github.com/Hilal-chi/Metagenomic_repo),
adapted for TRUBA and generalised so that **one set of scripts runs several projects**.

| Project | Config | Samples | Host | Trimmer |
|---|---|---|---|---|
| Human gut, Tanca et al. 2017, *Microbiome* 5:79 (ENA PRJEB19090) | `config/human_PRJEB19090.config` | 15 healthy subjects | human GRCh38.p14 | Trimmomatic |
| Pigeon (*Columba livia*) faeces, own sequencing | `config/pigeon.config` | 14 birds, 3 groups (BSH, BYH, KDH) | pigeon bColLiv1 | fastp |

The repository contains **scripts and settings only**: no reads, databases or results.

---

## How it works

**1. One config file per project** (`config/*.config`) holds everything project-specific:
paths, sample sheet, host genome, trimmer, Slurm partition/cores/time, database folder.

**2. One sample sheet per project** (`$SAMPLE_SHEET`), three whitespace-separated columns,
one line per sample. Line number = Slurm array task number.

```
BSH1 BSH1_S135_L002_R1_001.fastq.gz BSH1_S135_L002_R2_001.fastq.gz
```

**3. `submit.sh`** submits any step for any project:

```bash
cd /arf/home/gbagci/metagenome_pipeline
bash submit.sh config/pigeon.config scripts/02_assembly_free/metaphlan_array.slurm
```

It reads the config, then calls `sbatch` with the partition, cores, time and log folder
of that project (`$BASE/<stage>/logs/`), and passes the config to the job script.

- Scripts named `*_array.slurm` run **once per sample**; the array size is counted from the sample sheet.
- Rerun only some samples: add `--array=4,6`
- Fewer cores for light steps: add `-c 8` (the last `-c` wins).
  FastQC, MultiQC and the host index cannot use more than a few cores
  (`fastqc_array -c 8`, `multiqc -c 4`, `host_index -c 8`); all heavy steps
  run with the config default of 64.
- See the command without submitting: `DRY=1 bash submit.sh ...`
- `submit.sh` changes to `$BASE` (scratch) before `sbatch`, as TRUBA requires.

Scripts ending in `.sh` are light and run on the login node:
`bash scripts/03_assembly_based/mag_filter.sh config/pigeon.config`

---

## Steps

Run in this order. Outputs go to `$BASE` of the project (on scratch).

### 00_input – check and prepare the raw data
| Script | When | What |
|---|---|---|
| `md5_check.slurm` | data from a sequencing provider | compares every fastq with the provider's `.md5` files |
| `combine_runs.slurm` | public ENA data split into several runs | MD5 check against the ENA report, joins runs per sample, writes the sample sheet |

### 01_preprocessing – clean reads
| Script | What |
|---|---|
| `host_index.slurm` (`-c 8`) | minimap2 index of the host genome (`-x sr`); never overwrites an existing index |
| `fastqc_array.slurm` (`-c 8`) | FastQC at raw / trimmed / dehosted stage (stages not yet present are skipped) |
| `preprocess_array.slurm` | trimming (`TRIMMER=fastp` or `trimmomatic`) → host removal (minimap2 + `samtools fastq -f 12 -F 256`) → read counts |
| `multiqc.slurm` (`-c 4`) | one MultiQC page per stage (+ fastp), `stats/read_counts_all.tsv` |

Main output: `$PREP_DIR/dehosted_reads/<S>_R1.dehost.fq.gz`, `_R2...`

### 02_assembly_free – who is there and what can they do
| Script | What |
|---|---|
| `metaphlan_db_install.slurm`, `humann_db_install.slurm` | one-time database downloads (shared by all projects) |
| `metaphlan_array.slurm` | MetaPhlAn 4 taxonomic profile per sample |
| `humann_array.slurm` | HUMAnN 3 gene families and pathways per sample (resumable, see below) |
| `assembly_free_merge.slurm` (`-c 4`) | merged MetaPhlAn tables; joined, relative and unstratified HUMAnN tables |

### 03_assembly_based – genomes from the community
| Order | Script | What |
|---|---|---|
| 1 | `assembly_array.slurm` | metaSPAdes per sample + metaQUAST (resumable) |
| 2 | `mapping_array.slurm` | contigs ≥ 2 kb; reads of **all** samples mapped to each assembly (multi-sample coverage) |
| 3 | `binning_array.slurm` | MetaBAT2, MaxBin2, CONCOCT |
| 4 | `dastool_array.slurm` | DAS Tool: best non-redundant bin set per sample |
| 5 | `checkm2_db_install.slurm` → `checkm2_run.slurm` | completeness / contamination |
| 6 | `mag_filter.sh` | MAGs: HQ (≥ 90 % / ≤ 5 %) and MQ (≥ 50 % / < 10 %), separate folders |
| 7 | `gtdbtk_db_extract.slurm` → `gtdbtk_run.slurm` (`-c 56`) | GTDB-Tk taxonomy (GTDB R232) |
| 8 | `card_db_install.slurm` → `contig_arg_array.slurm` | ARGs on all contigs: Prodigal + DIAMOND vs CARD |
| 9 | `amrfinder_db_install.slurm` → `amrfinder_run.slurm` | ARGs in MAGs: AMRFinderPlus |
| 10 | `mag_catalog.sh` | one table per MAG: quality, taxonomy, ARGs |
| 11 | `arg_mag_link.sh` | which contig-level ARGs sit in which MAG |

### 04_visualization
`human_visualization.R` – figures for the human project (run in R on a local computer
after copying the result tables). A pigeon version with group comparisons is planned.

---

## The 4-hour limit on the debug partition

Both projects run on `debug` (max 4 h, starts quickly) with 64 cores per job.
Reads are never subsampled; long steps are made to finish or to continue instead:

- **More cores**: 64 instead of 16 makes DIAMOND / metaSPAdes / minimap2 much faster.
  Example: DIAMOND for human S36 took ~11 min on 16 cores, ~3.5 min on 56.
- **Resubmit after TIMEOUT**: `assembly_array` continues with `metaspades.py --restart-from last`;
  `humann_array` uses `--resume`. Resubmit only the affected samples with `--array=...`.
- **HUMAnN resume needs a fixed temp folder.** With `--remove-temp-output`, HUMAnN 3.9 writes
  to a new random-named folder on every run (`<S>_humann_temp_kq499cum`), so `--resume` finds
  nothing and starts from zero. `humann_array` therefore runs without that option (folder
  `<S>_humann_temp`) and deletes the folder itself once the sample has finished.
  A step that was cut off (usually DIAMOND) still restarts from its beginning.
- Steps with skip markers (mapping BAMs, binner `.done` files, CheckM2, AMRFinderPlus)
  continue where they stopped.

---

## Software (conda environments, Miniforge)

| Environment | Main tools |
|---|---|
| `preprocessing` | Trimmomatic 0.41, fastp 1.4.0, minimap2 2.31, samtools 1.24, bedtools 2.31.1, FastQC 0.13.0, MultiQC 1.35 |
| `biobakery_env` | MetaPhlAn 4.1.1, HUMAnN 3.9 (pip, `--no-deps`), DIAMOND 2.0.15, Bowtie2 2.5.4, glpk |
| `assembly_env` | SPAdes 4.3.0, QUAST 5.3.0 |
| `binning_env` | Bowtie2 2.5.5, samtools, MetaBAT 2.18, MaxBin 2.2.7, libboost 1.85 |
| `concoct_env` | CONCOCT 1.1.0 |
| `dastool_env` | DAS Tool 1.1.7 |
| `checkm2_env` | CheckM2 1.1.0 (database v3), DIAMOND 2.2.9, Prodigal 2.6.3, scikit-learn 1.6.1 |
| `gtdbtk_env` | GTDB-Tk 2.8.0 (data R232) |
| `card_env` | Prodigal 2.6.3, DIAMOND 2.2.9 (CARD protein homolog model) |
| `amrfinder_env` | AMRFinderPlus 4.2.7, Prodigal 2.6.3 |

- Exact versions of every package: `envs/*.yml`, exported with `conda env export --no-builds`.
- Rebuild an environment: `conda env create -f envs/binning_env.yml`
- DIAMOND versions differ on purpose: HUMAnN 3.9 needs 2.0.15 (format of its UniRef90 database);
  the CARD database was built and is searched with 2.2.9.

## Databases (`$DB_DIR`, shared by all projects)

MetaPhlAn `mpa_vJun23_CHOCOPhlAnSGB_202403` · HUMAnN ChocoPhlAn v201901_v31, UniRef90 v201901b ·
CheckM2 v3 · GTDB R232 · CARD (protein homolog model) · AMRFinderPlus

## Host genomes

| Project | Genome | Accession |
|---|---|---|
| human | GRCh38.p14 (NCBI RefSeq, downloaded with NCBI Datasets) | GCF_000001405.40 |
| pigeon | *Columba livia* bColLiv1.pat.W.v2 (NCBI RefSeq) | GCF_036013475.1 |

---

## Method notes

- **Trimmer choice.** fastp detects adapters itself and removes poly-G tails (2-colour Illumina
  instruments); default for new data. Trimmomatic needs the adapter file of the library kit;
  kept for the human project (Nextera XT), whose results were produced with it.
  The choice is made from the raw FastQC/MultiQC report.
- **Host removal.** Both projects now use `minimap2 -ax sr | samtools fastq -f 12 -F 256`.
  The human data were originally processed via BAM → sort → `bedtools bamtofastq`; on subject S36
  both routes kept exactly the same read pairs (869,381).
- **Human host index** was built with minimap2 default index settings (not `-x sr`);
  new indexes are built with `-x sr`.

## Adding a new project

1. Copy a config, change `PROJECT`, `BASE`, `RAW_DIR`, `SAMPLE_SHEET`, `HOST_*`, `PREP_DIR`, `TRIMMER`.
2. Write the sample sheet (`sample R1_file R2_file`).
3. Check the raw data (`00_input`), build the host index, look at raw FastQC, choose the trimmer.
4. Run the steps in order with `submit.sh`.

## Status

Tested through the repository, compared with the original results:

| Test | Data | Result |
|---|---|---|
| `md5_check` | pigeon, 36 files | all OK |
| `preprocess_array` | pigeon KDH3, human S36 | read counts identical to the original |
| `-c` override in `submit.sh` | `host_index` with `-c 8` | Slurm allocated 8 cores (last `-c` wins) |
| `assembly_free_merge` | human, 15 samples | all 7 merged tables byte-identical |
| `humann_array` resume | human S36, cut at 10 min during DIAMOND, resubmitted | finished steps skipped; pathabundance identical up to rounding (max. relative difference 2e-15) |

Not yet run in this form: `host_index` (index build), `fastqc_array`, `multiqc`,
`metaphlan_array` and all of `03_assembly_based` (including the metaSPAdes restart).
They are converted from the versions that produced the existing results.
