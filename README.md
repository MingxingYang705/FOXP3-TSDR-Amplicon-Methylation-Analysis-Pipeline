# FOXP3 TSDR Amplicon Methylation Pipeline

[![Snakemake](https://shields.io≥7.0-brightgreen.svg)](https://readthedocs.io)
[![Bioinformatics](https://shields.io)]()

An automated **Snakemake** workflow and downstream **R Markdown** analysis suite for targeted amplicon bisulfite sequencing to quantify DNA methylation at the **Treg-Specific Demethylated Region (TSDR)** of the ***FOXP3*** gene.

The pipeline automates quality control, adapter trimming, Bismark alignment (`chrX`), methylation calling, file aggregation, and downstream quantification, single-read pattern visualization, and X-inactivation sex correction.

---

## 🧬 Biological Background: *FOXP3* & TSDR

* **Master Regulator of Tregs:** The *FOXP3* gene (located on `chrX`) encodes the forkhead box P3 transcription factor, essential for the development and immunosuppressive function of regulatory T cells (Tregs).
* **Epigenetic Role of the TSDR:** The **Treg-Specific Demethylated Region (TSDR / CNS2)** is a conserved CpG-rich intronic enhancer within *FOXP3*:
  * **Thymic-derived Tregs (tTregs):** Completely **demethylated**, enabling stable *FOXP3* expression and suppressive function.
  * **Conventional T cells (Tconvs) & unstable iTregs:** Heavily **methylated**, silencing stable enhancer activity.
* **Clinical & Analytical Relevance:** Quantifying TSDR demethylation at both bulk CpG and single-read (`CpG_OT`) resolution serves as the gold-standard epigenetic biomarker to accurately enumerate stable Tregs.
  > **Note on Sex Differences:** Because *FOXP3* is X-linked, random X-chromosome inactivation in female cells yields ~50% baseline TSDR demethylation in pure Tregs (compared to ~100% in male Tregs), requiring sex-based correction for female samples.

---

## 📋 Prerequisites

### Bioinformatics Pipeline (Conda Environment: `amplicon`)

| Tool | Purpose |
| :--- | :--- |
| **Snakemake** (`>=7.0`) | Workflow management and parallel execution |
| **FastQC** | Raw sequencing read quality control |
| **Trim Galore** (`Cutadapt`) | Quality filtering (`Q30`, min length `50 bp`) & adapter trimming |
| **Bismark** (`Bowtie2`) | Bisulfite-converted read alignment & methylation extraction |
| **Samtools** | BAM sorting and indexing |

### Downstream Statistical & Visualization Analysis
* **R** (`>= 4.0`) & **RStudio** (with `rmarkdown` and required visualization packages)

---

## 📁 Directory Structure

### Input Setup
Place `Snakefile` and paired-end FASTQ files (`*_R1_001.fastq.gz`, `*_R2_001.fastq.gz`) in your working directory, with the Bismark-indexed `chrX` reference genome located two levels up (`../../chrX`):

```text
├── chrX/                          # Bismark-indexed chrX reference (hg38/mm10)
└── project_dir/
    ├── Snakefile                  # Main Snakemake workflow
    ├── README.md                  # Documentation
    ├── SampleA_R1_001.fastq.gz    # Raw Read 1
    ├── SampleA_R2_001.fastq.gz    # Raw Read 2
    └── ...
```

### Output Structure & File Formats
```text
project_dir/
├── SampleA/                       # Per-sample intermediate files & FastQC reports
├── cov/                           # CpG coverage files (*.bismark.cov)
├── bam/                           # Sorted BAM & BAI files for IGV visualization
├── singleread/                    # Single-read methylation calls (CpG_OT_*.txt) & pattern heatmaps
└── cx/                            # Filtered CX reports (*_reduced.txt) & final methylation tables
```

| Output Directory | File Pattern | Key Columns / Description |
| :--- | :--- | :--- |
| `cov/` | `*.bismark.cov` | `<chr> <start> <end> <methylation_%> <count_M> <count_U>` |
| `bam/` | `*.sort.bam(.bai)` | Coordinate-sorted alignments ready for **IGV** inspection |
| `singleread/` | `CpG_OT_*.txt` | Read-level CpG methylation states (`Z` = methylated, `z` = unmethylated) for epiallele/co-methylation analysis |
| `cx/` | `*_reduced.txt` | Standard Bismark CX report (`chr, pos, strand, count_M, count_U, context, trinuc`) + **Col 8 (`total_reads = count_M + count_U`)**, with `0`-coverage sites removed |

---

## 🚀 Quick Start: Upstream Processing (Snakemake)

### 1. Activate Environment
```bash
conda activate amplicon
```

### 2. Dry-Run (Validate Workflow)
Preview the execution plan and shell commands without running jobs:
```bash
snakemake -n -p
```

### 3. Execute Pipeline
Run the workflow across 8 CPU cores. Use `--resources bismark_slots=1` on shared/distributed file systems (e.g., CephFS, Lustre) to serialize I/O-intensive alignment jobs:
```bash
snakemake --cores 8 --resources bismark_slots=1
```

---

## 📊 Downstream Analysis (R Markdown)

After the Snakemake pipeline completes, run the following R Markdown scripts to generate methylation metrics, single-read heatmaps, and sex-corrected methylation values:

### 4. Calculate Methylation, Coverage, and Conversion Rate
Place and run `1-TSDR_Amplicon-seq_Analysis_methylation_cov_conversionRate_caculation.Rmd` inside the `cx/` folder.
* **Outputs (in `cx/`):**
  * `CpG_Meth.csv` — CpG methylation percentages across samples
  * `CpG_cov.csv` — Sequencing read coverage per CpG site
  * `conversion.rate.csv` — Bisulfite conversion efficiency per sample

### 5. Single-Read Methylation Pattern Heatmaps *(Optional)*
Place `TSDR_bisulfite_amplicon_CpG_id.csv` and `2-TSDR_Amplicon-seq_Analysis_methylation_pattern_heatmap.Rmd` inside the `singleread/` folder, then run the R Markdown script.
* **Outputs (in `singleread/`):**
  * Single-read methylation pattern heatmaps for each sample (illustrating the demethylation patterns sorted by methylation).

### 6. X-Inactivation Sex Correction *(Optional)*
In female samples, one X chromosome is active and the other is randomly inactivated (methylated), which masks true TSDR demethylation levels. To adjust for this X-inactivation effect:
1. Create a `sex.csv` file containing your sample sex metadata (formatted according to `example_sex.csv`) and place it in the `cx/` folder.
2. Place and run `3-TSDR_Amplicon-seq_Analysis_methylation_correction_against_sex.Rmd` inside the `cx/` folder.
* **Output (in `cx/`):**
  * `CpG_Meth_all_corrected_against_sex.csv` — Sex-adjusted CpG methylation percentages.

---

## ⚙️ Snakemake Workflow Overview

1. **`setup_sample_dir`**: Auto-detects sample prefixes from `*_R1_001.fastq.gz` and stages input files into per-sample folders.
2. **`bismark_process`**:
   * Runs `FastQC` on raw FASTQ files.
   * Trims adapters and low-quality bases (`trim_galore -q 30 --length 50 --paired`).
   * Decompresses trimmed reads and utilizes node-local `/tmp` scratch space for `Bismark` alignment (`--no_stream_converted`).
   * Extracts cytosine methylation (`bismark_methylation_extractor --CX` & `coverage2cytosine --CX`).
   * Sorts and indexes BAM files via `Samtools`.
3. **`collect_cov` / `collect_bam` / `collect_singleread`**: Collects and decompresses target files into `cov/`, `bam/`, and `singleread/`.
4. **`collect_and_filter_cx`**: Uncompresses `CX_report.txt`, appends total read depth (`$4 + $5`), removes uncovered positions (`sum == 0`), and writes `*_reduced.txt`.

---

## 🛠️ Troubleshooting

* **Resuming Failed Runs:** If a job stops due to cluster limits or I/O errors, simply re-run `snakemake --cores 8 --resources bismark_slots=1`. Snakemake automatically skips completed samples.
* **Logs:** Detailed execution logs for every run are stored in `.snakemake/log/`.
