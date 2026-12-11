import glob
import os

raw_files = glob.glob("*_R1_001.fastq.gz") + glob.glob("*/*_R1_001.fastq.gz")
SAMPLES = sorted(list(set(os.path.basename(f).split("_")[0] for f in raw_files)))
EXCLUDE_DIRS = {"cov", "bam", "singleread", "cx", "results"}
SAMPLES = [s for s in SAMPLES if s not in EXCLUDE_DIRS]

rule all:
    input:
        expand("cov/{sample}_R1_001_val_1_bismark_bt2_pe.bismark.cov", sample=SAMPLES),
        expand("bam/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam", sample=SAMPLES),
        expand("bam/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam.bai", sample=SAMPLES),
        expand("singleread/CpG_OT_{sample}_R1_001_val_1_bismark_bt2_pe.txt", sample=SAMPLES),
        expand("cx/{sample}_cytosine.cov.CX_report.txt_reduced.txt", sample=SAMPLES),
        "results/CpG_Meth.csv",
        "results/CpG_cov.csv",
        "results/conversion.rate.csv",
        expand("results/heatmaps/{sample}.png", sample=SAMPLES),
        "results/CpG_Meth_all_corrected_against_sex.csv"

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
        gunzip -f {wildcards.sample}_R1_001_val_1.fq.gz {wildcards.sample}_R2_001_val_2.fq.gz
        mkdir -p /tmp/bismark_{wildcards.sample}
        bismark --no_stream_converted --temp_dir /tmp/bismark_{wildcards.sample} --genome ../../chrX -1 {wildcards.sample}_R1_001_val_1.fq -2 {wildcards.sample}_R2_001_val_2.fq
        rm -rf /tmp/bismark_{wildcards.sample}
        bismark_methylation_extractor --bedGraph --gzip --CX -p ./*bt2_pe.bam
        coverage2cytosine --genome_folder ../../chrX --gzip --CX -o {wildcards.sample}_cytosine.cov --dir ./ ./*.cov.gz
        ls ./*.bam | while read bam_id; do (samtools sort -O bam -o $(basename ${{bam_id}} ".bam").sort.bam ${{bam_id}}); done
        ls *.sort.bam | xargs -i samtools index {{}}
        """

rule collect_cov:
    input:
        "{sample}/{sample}_R1_001_val_1_bismark_bt2_pe.bismark.cov.gz"
    output:
        "cov/{sample}_R1_001_val_1_bismark_bt2_pe.bismark.cov"
    shell:
        """
        mkdir -p cov && cp {input} cov/ && gunzip -f cov/$(basename {input})
        """

rule collect_bam:
    input:
        bam = "{sample}/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam",
        bai = "{sample}/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam.bai"
    output:
        bam = "bam/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam",
        bai = "bam/{sample}_R1_001_val_1_bismark_bt2_pe.sort.bam.bai"
    shell:
        """
        mkdir -p bam && cp {input.bam} {input.bai} bam/
        """

rule collect_singleread:
    input:
        "{sample}/CpG_OT_{sample}_R1_001_val_1_bismark_bt2_pe.txt.gz"
    output:
        "singleread/CpG_OT_{sample}_R1_001_val_1_bismark_bt2_pe.txt"
    shell:
        """
        mkdir -p singleread && cp {input} singleread/ && gunzip -f singleread/$(basename {input})
        """

rule collect_and_filter_cx:
    input:
        "{sample}/{sample}_cytosine.cov.CX_report.txt.gz"
    output:
        "cx/{sample}_cytosine.cov.CX_report.txt_reduced.txt"
    shell:
        """
        mkdir -p cx && cp {input} cx/ && gunzip -f cx/$(basename {input})
        RAW_FILE="cx/$(basename {input} .gz)"
        awk '{{sum = $4 + $5; if (sum != 0) print $0, sum}}' "$RAW_FILE" > {output}
        rm "$RAW_FILE"
        """

rule calc_methylation:
    input:
        cx_files = expand("cx/{sample}_cytosine.cov.CX_report.txt_reduced.txt", sample=SAMPLES)
    output:
        meth = "results/CpG_Meth.csv",
        cov = "results/CpG_cov.csv",
        conv = "results/conversion.rate.csv"
    shell:
        """
        mkdir -p results
        Rscript - << 'EOF'
library(tidyverse)
filelist <- sort(list.files(path = "cx", pattern = "cytosine.cov.CX_report.txt_reduced.txt$", full.names = TRUE))
datalist <- lapply(filelist, function(x) read.table(x, header = FALSE))
sample_names <- str_split_fixed(basename(filelist), "_", n = 2)[, 1]
names(datalist) <- sample_names
for (i in seq_along(datalist)) {{
    colnames(datalist[[i]]) <- c("chr", "start", "strand", "count_meth", "count_unmeth", "C_context", "3-nucleotide_context", "cov")
    datalist[[i]]$cov <- datalist[[i]]$count_meth + datalist[[i]]$count_unmeth
}}
s.strand <- lapply(datalist, function(df) df %>% filter(strand == "+", cov > 100) %>% mutate(meth_perc = count_meth / cov))
cpg <- lapply(s.strand, function(df) df %>% filter(C_context == "CG"))
for (i in seq_along(cpg)) stopifnot(identical(cpg[[i]]$start, cpg[[1]]$start))
df.m <- do.call("cbind", lapply(cpg, function(x) x %>% select(meth_perc)))
names(df.m) <- sample_names
rownames(df.m) <- paste(cpg[[1]]$chr, cpg[[1]]$start, sep = "_")
write.csv(df.m, file = "{output.meth}")
df.c <- do.call("cbind", lapply(cpg, function(x) x %>% select(cov)))
names(df.c) <- sample_names
rownames(df.c) <- paste(cpg[[1]]$chr, cpg[[1]]$start, sep = "_")
write.csv(df.c, file = "{output.cov}")
con.rate <- lapply(s.strand, function(df) {{ chh <- df %>% filter(C_context == "CHH"); data.frame(mean = mean(1 - chh$meth_perc), sd = sd(1 - chh$meth_perc)) }})
names(con.rate) <- sample_names
write.csv(do.call("rbind", con.rate), file = "{output.conv}")
EOF
        """

rule plot_heatmap:
    input:
        sr_files = expand("singleread/CpG_OT_{sample}_R1_001_val_1_bismark_bt2_pe.txt", sample=SAMPLES),
        cpg_id = "TSDR_bisulfite_amplicon_CpG_id.csv"
    output:
        pngs = expand("results/heatmaps/{sample}.png", sample=SAMPLES)
    shell:
        """
        mkdir -p results/heatmaps
        Rscript - << 'EOF'
library(tidyverse)
library(pheatmap)
library(RColorBrewer)
library(reshape2)
cpg <- read.csv("{input.cpg_id}", header = FALSE)
colnames(cpg) <- c("chr", "start", "end")
cpg$newCPG <- paste(cpg$chr, cpg$start, sep = "_")
filelist <- sort(list.files(path = "singleread", pattern = "1_bismark_bt2_pe.txt$", full.names = TRUE))
list.my <- lapply(filelist, function(x) read.table(x, header = FALSE, skip = 1))
for (i in seq_along(list.my)) colnames(list.my[[i]]) <- c("read", "strand", "chr", "CpG", "methyl")
sample.name <- str_split_fixed(basename(filelist), "_", n = 8)[, 3]
names(list.my) <- sample.name
save_pheatmap_png <- function(x, filename, width = 1100, height = 1000, res = 300) {{
    png(filename, width = width, height = height, res = res)
    grid::grid.newpage()
    grid::grid.draw(x$gtable)
    dev.off()
}}
for (i in seq_along(list.my)) {{
    df <- list.my[[i]][list.my[[i]]$CpG %in% cpg$start, ]
    df$newCPG <- paste(df$chr, df$CpG, sep = "_")
    df$meth <- ifelse(df$methyl == "Z", 1, 0)
    wide <- column_to_rownames(dcast(df, read ~ newCPG, value.var = "meth"), "read")[, cpg$newCPG]
    wide <- arrange(wide, desc(rowMeans(wide, na.rm = TRUE)))
    wide <- wide[rowSums(is.na(wide)) <= 3, ]
    hm <- pheatmap(wide, color = c("#2166AC", "#B2182B"), legend_breaks = 0:1, legend_labels = c("Unmethylated", "Methylated"), show_rownames = FALSE, show_colnames = TRUE, cluster_rows = FALSE, cluster_cols = FALSE, fontsize = 6, silent = TRUE)
    save_pheatmap_png(hm, paste0("results/heatmaps/", sample.name[i], ".png"))
}}
EOF
        """

rule correct_against_sex:
    input:
        meth = "results/CpG_Meth.csv",
        sex = "sex.csv"
    output:
        corrected = "results/CpG_Meth_all_corrected_against_sex.csv"
    shell:
        """
        Rscript - << 'EOF'
library(tidyverse)
meth <- read.csv("{input.meth}", header = TRUE, row.names = 1, check.names = FALSE)
sex <- read.csv("{input.sex}", header = TRUE, row.names = 1)

colnames(meth) <- gsub("\\\\-", ".", colnames(meth))
rownames(sex) <- gsub("\\\\-", ".", rownames(sex))

missing_samples <- setdiff(colnames(meth), rownames(sex))
if (length(missing_samples) > 0) {{
    stop(paste("Missing samples in sex.csv:", paste(missing_samples, collapse = ", ")))
}}

sex <- sex[colnames(meth), , drop = FALSE]
stopifnot(identical(colnames(meth), rownames(sex)))

correct.meth <- meth
for (i in seq_along(sex$Sex)) {{
    if (sex$Sex[i] == "female") correct.meth[, i] <- 2 * meth[, i] - 1 else correct.meth[, i] <- meth[, i]
}}
correct.meth[correct.meth < 0] <- 0.01
write.csv(correct.meth, "{output.corrected}")
EOF
        """

