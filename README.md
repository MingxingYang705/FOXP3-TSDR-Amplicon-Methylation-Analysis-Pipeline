# FOXP3 TSDR Amplicon Methylation Analysis Pipeline (Snakemake)

> **What's New in v2.0.0:** Fully consolidated into a **single-file, end-to-end Snakemake workflow**. Downstream R analyses (methylation/coverage/conversion rate calculation, single-read methylation pattern heatmaps, and female X-inactivation sex correction) are now seamlessly embedded as automated Snakemake rules outputting directly to `results/`.

An automated, end-to-end Snakemake workflow for targeted amplicon bisulfite sequencing to quantify DNA methylation at the **Treg-Specific Demethylated Region (TSDR)** of the ***FOXP3*** gene. The pipeline handles raw read QC, adapter trimming, Bismark alignment (against `chrX`), methylation extraction, single-read heatmap generation, and sex-adjusted methylation calculation in one execution.

---

## 🧬 Biological Background: *FOXP3* & TSDR

* **Master Regulator of Regulatory T Cells (Tregs):** The *FOXP3* gene, located on the X chromosome (`chrX`), encodes the forkhead box P3 transcription factor, essential for the development, maintenance, and immunosuppressive function of CD4+CD25+ regulatory T cells (Tregs).
* **Epigenetic Marker of Treg Stability:** The **TSDR** (also known as CNS2, Conserved Non-coding Sequence 2) is an evolutionarily conserved CpG-rich intronic enhancer within the *FOXP3* locus.
  * In stable, thymic-derived Tregs, the TSDR is **completely demethylated**, allowing continuous transcription factor binding and stable *FOXP3* expression.
  * In conventional effector T cells (Tconvs), transiently activated T cells, or unstable *in vitro*-induced Tregs (iTregs), the TSDR remains **heavily methylated**.
* **X-Inactivation Correction:** Because *FOXP3* is X-linked, random X-chromosome inactivation in female samples results in ~50% baseline methylation in Tregs. This pipeline automatically adjusts female methylation values based on sample sex metadata.
* **FOXP3 TSDR Amplicon-seq methylation quantification is the normal analysis in the Immuno-Epigenetics (Prof. Dr. Julia Polansky-Biskup), BIH Center for Regenerative Therapies (BCRT), Berlin Institute of Health (BIH)@Charité – Universitätsmedizin Berlin. 

---

## 📋 Prerequisites & Dependencies

Create and activate a dedicated Conda environment containing both the bioinformatics CLI tools and required R packages:

### 1. Create Conda Environment & Install Bioinformatics Tools
```bash
conda create -n amplicon
conda activate amplicon
conda install -y -c bioconda -c conda-forge fastqc cutadapt multiqc trim-galore bowtie2 bismark samtools snakemake
```

### 2. Install Required R Packages
Ensure `R` is available in the environment along with the packages used by the embedded R rules:
```bash
conda install -y -c conda-forge r-base r-tidyverse r-pheatmap r-rcolorbrewer r-reshape2
```

---

## 📁 Directory Structure

### Before Running
Place the `Snakefile`, all paired-end raw sequencing files (`*_R1_001.fastq.gz` and `*_R2_001.fastq.gz`), and the two metadata/reference CSV files (`TSDR_bisulfite_amplicon_CpG_id.csv` and `sex.csv`) in the same working directory. Ensure the Bismark-indexed `chrX` reference genome is located two levels up (`../../chrX`):

```text
Amplicon/
├── chrX/                                      # Bismark reference genome index folder for chrX (at ../../chrX)
└── working_dir/
    ├── Snakefile                              # Consolidated end-to-end Snakemake workflow
    ├── README.md                              # Documentation
    ├── TSDR_bisulfite_amplicon_CpG_id.csv     # Target TSDR CpG coordinates (chr, start, end; no header)
    ├── sex.csv                                # Sample sex metadata for X-inactivation correction
    ├── test-01_R1_001.fastq.gz                # Sample raw Read 1
    ├── test-01_R2_001.fastq.gz                # Sample raw Read 2
    └── ...
```

### Required Metadata Files
1. **`TSDR_bisulfite_amplicon_CpG_id.csv`**: A headerless 3-column CSV specifying target CpG sites (`chr`, `start`, `end`) used to filter and order columns in the single-read heatmaps.
2. **`sex.csv`**: Sample metadata mapping sample IDs to biological sex (``male`/`female`, matching your `correct_against_sex` rule logic) to correct for female X-inactivation.

### After Running
Upon completion, the pipeline generates per-sample working folders, intermediate aggregated directories, and a final `results/` directory:

```text
working_dir/
├── cov/                           # Uncompressed methylation coverage files (*.bismark.cov)
├── bam/                           # Sorted and indexed BAM/BAI files (ready for IGV visualization)
├── singleread/                    # Uncompressed single-read CpG_OT methylation calls
├── cx/                            # Filtered CX reports removing zero-coverage sites (*_reduced.txt)
└── results/                       # Final analytical tables and figures
    ├── CpG_Meth.csv                                   # Raw CpG methylation percentage matrix (+ strand, cov > 100)
    ├── CpG_cov.csv                                    # CpG read coverage depth matrix
    ├── conversion.rate.csv                            # Bisulfite conversion efficiency (mean & SD from CHH context)
    ├── CpG_Meth_all_corrected_against_sex.csv         # Sex-adjusted CpG methylation matrix
    └── heatmaps/                                      # Single-read methylation pattern heatmaps per sample
        ├── test-01.png
        └── ...
```

---

## 🚀 Usage

### 1. Activate the Conda Environment
```bash
conda activate amplicon
```

### 2. Dry-Run (Recommended)
Verify sample detection, rule dependencies, and shell commands without executing jobs:
```bash
snakemake -n -p
```

### 3. Run the End-to-End Pipeline
When running on a Linux cluster or distributed file system (such as CephFS), include `--resources bismark_slots=1` to serialize I/O-heavy alignment steps and prevent read-pair stream mismatches:
```bash
snakemake --cores 8 --resources bismark_slots=1
```

---

## ⚙️ Workflow Rules Overview

1. **`setup_sample_dir`**: Auto-detects sample prefixes from `*_R1_001.fastq.gz`, creates per-sample subdirectories, and copies raw FASTQ files.
2. **`bismark_process`**:
   * Runs `FastQC` on raw reads and trims adapters/low-quality bases (`-q 30 --length 50`) via `Trim Galore`.
   * Aligns paired reads against `chrX` with `Bismark` using node-local `/tmp` scratch space (`--no_stream_converted`).
   * Extracts whole-cytosine (`--CX`) methylation calls (`bismark_methylation_extractor` & `coverage2cytosine`) and generates sorted/indexed `.bam`/`.bai` files (`Samtools`).
3. **`collect_cov` / `collect_bam` / `collect_singleread` / `collect_and_filter_cx`**: Organizes outputs into `cov/`, `bam/`, `singleread/`, and filters zero-coverage positions into `cx/*_reduced.txt`.
4. **`calc_methylation`**: Filters forward-strand (`+`) cytosines with `cov > 100` to output `results/CpG_Meth.csv`, `results/CpG_cov.csv`, and CHH-based bisulfite conversion rates (`results/conversion.rate.csv`).
5. **`plot_heatmap`**: Maps single-read `CpG_OT` calls to `TSDR_bisulfite_amplicon_CpG_id.csv` (filtering reads with `>3` missing sites) and renders methylation pattern heatmaps (`results/heatmaps/{sample}.png`).
6. **`correct_against_sex`**: Adjusts female X-linked TSDR methylation values using `sex.csv` to produce `results/CpG_Meth_all_corrected_against_sex.csv`.

---

## 🛠️ Troubleshooting & Notes

* **Sample Naming Convention**: Sample IDs are parsed from the prefix before the first underscore (`_`) in `*_R1_001.fastq.gz` (e.g., `test-01_R1_001.fastq.gz` -> `test-01`). Avoid using underscores inside the sample ID prefix itself.
* **Resuming Interrupted Runs**: Snakemake tracks completed outputs automatically. Re-run `snakemake --cores 8 --resources bismark_slots=1` after fixing any error to resume from the failed step.
* **Execution Logs**: Detailed logs for every rule and run are saved in `.snakemake/log/`.


## 🙏 Acknowledgements

I would like to thank **Prof. Julia Polánsky** for her guidance, supervision, and continuous support. 
I would like to thank **Dr. Christopher Kreßler** as well for his insightful discussions and valuable assistance. **Dr. Christopher** is in charge of the wet-lab experiments for *FOXP3* TSDR targeted amplicon bisulfite sequencing. His ongoing experimental work directly drove the continuous development, testing, and refinement of this pipeline.
