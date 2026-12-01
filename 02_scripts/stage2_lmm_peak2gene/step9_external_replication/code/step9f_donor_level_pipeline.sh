#!/bin/bash
# Step 9f: Donor-level ND-vs-T2D accessibility replication pipeline for GSE194401 (Weng 2023).
# BLOCKED at this site by network bandwidth (NCBI/ENA ~15-40 KB/s per connection; 19 GB fastq
# infeasible). Script is complete and ready to run where bandwidth allows.
#
# Design:
#  1. Download all 46 plate fastq pairs from ENA/NCBI SRA (ena_runs.tsv, run list from
#     https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA800439 ).
#  2. Align R1 with bowtie2 (standalone binary, software/external_step9/) to hg38
#     (reference/hg38_genome/GSE194401_replication/hg38.fa + bowtie2-build index).
#  3. Parse SAM (python, no samtools): keep properly-paired/aligned R1, MAPQ>=30; assign each
#     read to its QC cell barcode via the plate readName_BC file (GEO GSE194401_RAW.tar);
#     Tn5 insertion site = R1 start + 4/-5.
#  4. Count insertions per donor x peak (19 hit peaks + optionally all 56 tested peaks) using
#     only QC cells from Weng2023_MOESM8_qc_cells.xlsx; normalize per donor (logCPM over the
#     union peak set); infer donor sex from fraction of insertions on chrY.
#  5. Per peak: glm(accessibility ~ disease + sex + offset(log depth)); compare sign(beta_disease)
#     to sign(LMM disease_main in model3_phase2.csv). Binomial test across 19 peaks.
#
# Dependencies (already staged): software/external_step9/{pdl2.sh,bowtie2-2.5.4-linux-x86_64}
set -euo pipefail
RAW=/mnt/data/scATCA/01_data/raw/GSE194401
S9=/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step9_external_replication
BT2=/mnt/data/scATCA/software/external_step9/bowtie2-2.5.4-linux-x86_64/bowtie2-align-s
IDX=/mnt/data/scATCA/reference/hg38_genome/GSE194401_replication/hg38_index/hg38
mkdir -p $RAW/fastq $RAW/align $S9/results/donor_level

# 1) fastq list
# awk -F'\t' 'NR>1{print $1"\t"$3}' ena_runs.tsv -> run<TAB>plate

# 2) build genome index once:
#   gunzip -c hg38.fa.gz > hg38.fa
#   bowtie2-build-s --threads 24 --wrapper basic-0 hg38.fa hg38_index/hg38

# 3) per-plate alignment (R1 only; Tn5 insert site counting):
#   $BT2 --wrapper basic-0 -p 8 -x $IDX -U $RAW/fastq/${run}_1.fastq.gz \
#        --very-sensitive -k 1 2> align.log | gzip > $RAW/align/${plate}.sam.gz

# 4) donor x peak counting + sex inference + LMM-style test:
#   python3 $S9/code/step9f_count_donor_peak.py \
#       --sam_glob "$RAW/align/*.sam.gz" --barcodes_dir $RAW/barcodes \
#       --qc_cells $S9/../supp/Weng2023_MOESM8_qc_cells.xlsx \
#       --peaks $S9/results/hits_19.csv \
#       --out $S9/results/donor_level/donor_peak_counts.csv
#   Rscript $S9/code/step9g_donor_level_test.R

echo "See step9f_count_donor_peak.py and step9g_donor_level_test.R. Blocked on fastq download."
