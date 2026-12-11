import glob
import os

#  Automatically detect sample names in the current directory (supports both unmoved raw files and files already moved into sample folders)
raw_files = glob.glob("*_R1_001.fastq.gz") + glob.glob("*/*_R1_001.fastq.gz")
SAMPLES = sorted(list(set(
    os.path.basename(f).split("_")[0] for f in raw_files
)))

# Exclude output directory names to prevent misidentification
EXCLUDE_DIRS = {"cov", "bam", "singleread", "cx"}
SAMPLES = [s for s in SAMPLES if s not in EXCLUDE_DIRS]

rule all:
    input:
        expand("cov/{sample}_R1_001_val_1_bismark_bt2_pe.bismark.cov", sample=SAMPLES),
        expand("bam/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam", sample=SAMPLES),
        expand("bam/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam.bai", sample=SAMPLES),
        expand("singleread/CpG_OT_{sample}_R1_001_val_1_bismark_bt2_pe.txt", sample=SAMPLES),
        expand("cx/{sample}_cytosine.cov.CX_report.txt_reduced.txt", sample=SAMPLES)

# Create sample directories and copy fastq.gz (use cp to prevent Snakemake from re-running due to missing raw files)
rule setup_sample_dir:
    input:
        r1 = "{sample}_R1_001.fastq.gz",
        r2 = "{sample}_R2_001.fastq.gz"
    output:
        r1 = "{sample}/{sample}_R1_001.fastq.gz",
        r2 = "{sample}/{sample}_R2_001.fastq.gz"
    shell:
        """
        mkdir -p {wildcards.sample}
        cp -n {input.r1} {output.r1}
        cp -n {input.r2} {output.r2}
        """

# Core preprocessing, alignment, methylation extraction, and BAM sorting/indexing (retaining your exact original commands and order)
rule bismark_process:
    input:
        r1 = "{sample}/{sample}_R1_001.fastq.gz",
        r2 = "{sample}/{sample}_R2_001.fastq.gz"
    output:
        cov = "{sample}/{sample}_R1_001_val_1_bismark_bt2_pe.bismark.cov.gz",
        bam = "{sample}/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam",
        bai = "{sample}/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam.bai",
        cpg = "{sample}/CpG_OT_{sample}_R1_001_val_1_bismark_bt2_pe.txt.gz",
        cx  = "{sample}/{sample}_cytosine.cov.CX_report.txt.gz"
    resources:
        bismark_slots = 1
    shell:
        """
        cd {wildcards.sample}
        fastqc ./*fastq.gz
        trim_galore --cores 1 -q 30 --phred33 --length 50 --stringency 3 -e 0.1 --paired --fastqc -o ./ {wildcards.sample}_R1_001.fastq.gz {wildcards.sample}_R2_001.fastq.gz
        
        # Decompress first and use local /tmp to completely avoid R1/R2 read misalignment caused by streaming .gz files on CephFS
        gunzip -f {wildcards.sample}_R1_001_val_1.fq.gz {wildcards.sample}_R2_001_val_2.fq.gz
        mkdir -p /tmp/bismark_{wildcards.sample}
        bismark --no_stream_converted --temp_dir /tmp/bismark_{wildcards.sample} --genome ../../chrX -1 {wildcards.sample}_R1_001_val_1.fq -2 {wildcards.sample}_R2_001_val_2.fq
        rm -rf /tmp/bismark_{wildcards.sample}
        
        bismark_methylation_extractor --bedGraph --gzip --CX -p ./*bt2_pe.bam
        coverage2cytosine --genome_folder ../../chrX --gzip --CX -o {wildcards.sample}_cytosine.cov --dir ./ ./*.cov.gz
        ls ./*.bam | while read bam_id; do (samtools sort -O bam -o $(basename ${{bam_id}} ".bam").sort.bam ${{bam_id}}); done
        ls *.sort.bam | xargs -i samtools index {{}}
        """

# Step 3: Collect and decompress cov files
rule collect_cov:
    input:
        "{sample}/{sample}_R1_001_val_1_bismark_bt2_pe.bismark.cov.gz"
    output:
        "cov/{sample}_R1_001_val_1_bismark_bt2_pe.bismark.cov"
    shell:
        """
        mkdir -p cov
        cp {input} cov/
        gunzip -f cov/$(basename {input})
        """

# Step 4: Collect bam and bai files
rule collect_bam:
    input:
        bam = "{sample}/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam",
        bai = "{sample}/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam.bai"
    output:
        bam = "bam/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam",
        bai = "bam/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam.bai"
    shell:
        """
        mkdir -p bam
        cp {input.bam} {input.bai} bam/
        """

# Step 5: Collect and decompress singleread files
rule collect_singleread:
    input:
        "{sample}/CpG_OT_{sample}_R1_001_val_1_bismark_bt2_pe.txt.gz"
    output:
        "singleread/CpG_OT_{sample}_R1_001_val_1_bismark_bt2_pe.txt"
    shell:
        """
        mkdir -p singleread
        cp {input} singleread/
        gunzip -f singleread/$(basename {input})
        """

# Step 6: Collect and decompress cx files, and filter out regions with 0 reads
rule collect_and_filter_cx:
    input:
        "{sample}/{sample}_cytosine.cov.CX_report.txt.gz"
    output:
        "cx/{sample}_cytosine.cov.CX_report.txt_reduced.txt"
    shell:
        """
        mkdir -p cx
        cp {input} cx/
        gunzip -f cx/$(basename {input})
        RAW_FILE="cx/$(basename {input} .gz)"
        awk '{{sum = $4 + $5; if (sum != 0) print $0, sum}}' "$RAW_FILE" > {output}
        rm "$RAW_FILE"
        """
