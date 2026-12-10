import glob
import os

# 自動偵測當前目錄下的樣本名稱（支援尚未移動的原始檔，也支援已經被移進樣本資料夾的檔案）
raw_files = glob.glob("*_R1_001.fastq.gz") + glob.glob("*/*_R1_001.fastq.gz")
SAMPLES = sorted(list(set(
    os.path.basename(f).split("_")[0] for f in raw_files
)))

# 排除結果資料夾名稱，確保不會誤判
EXCLUDE_DIRS = {"cov", "bam", "singleread", "cx"}
SAMPLES = [s for s in SAMPLES if s not in EXCLUDE_DIRS]

rule all:
    input:
        expand("cov/{sample}_R1_001_val_1_bismark_bt2_pe.bismark.cov", sample=SAMPLES),
        expand("bam/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam", sample=SAMPLES),
        expand("bam/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam.bai", sample=SAMPLES),
        expand("singleread/CpG_OT_{sample}_R1_001_val_1_bismark_bt2_pe.txt", sample=SAMPLES),
        expand("cx/{sample}_cytosine.cov.CX_report.txt_reduced.txt", sample=SAMPLES)

# 步驟 1：建立各樣本資料夾並複製 fastq.gz（使用 cp 避免原始檔消失導致 Snakemake 重跑）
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

# 步驟 2：核心前處理、比對、甲基化提取與 BAM 排序索引（完整保留你的原始指令與順序）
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
        
        # 先解壓並使用本機 /tmp，徹底避免 CephFS 串流讀取 .gz 造成 R1/R2 序列錯位
        gunzip -f {wildcards.sample}_R1_001_val_1.fq.gz {wildcards.sample}_R2_001_val_2.fq.gz
        mkdir -p /tmp/bismark_{wildcards.sample}
        bismark --no_stream_converted --temp_dir /tmp/bismark_{wildcards.sample} --genome ../../chrX -1 {wildcards.sample}_R1_001_val_1.fq -2 {wildcards.sample}_R2_001_val_2.fq
        rm -rf /tmp/bismark_{wildcards.sample}
        
        bismark_methylation_extractor --bedGraph --gzip --CX -p ./*bt2_pe.bam
        coverage2cytosine --genome_folder ../../chrX --gzip --CX -o {wildcards.sample}_cytosine.cov --dir ./ ./*.cov.gz
        ls ./*.bam | while read bam_id; do (samtools sort -O bam -o $(basename ${{bam_id}} ".bam").sort.bam ${{bam_id}}); done
        ls *.sort.bam | xargs -i samtools index {{}}
        """

# 步驟 3：整理 cov 檔案並解壓縮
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

# 步驟 4：整理 bam 與 bai 檔案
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

# 步驟 5：整理 singleread 檔案並解壓縮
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

# 步驟 6：整理 cx 檔案、解壓縮並過濾 reads 為 0 的區域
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