#!/bin/bash
# Step 9f runner: align (bowtie2 R1) + count Tn5 insertions per plate, streaming.
# 3 plates concurrently x 6 threads each. No SAM on disk (piped into counter).
set -u
RAW=/mnt/data/scATCA/01_data/raw/GSE194401
S9=/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step9_external_replication
BT2=/mnt/data/scATCA/software/external_step9/bowtie2-2.5.4-linux-x86_64/bowtie2-align-s
IDX=/mnt/data/scATCA/reference/hg38_genome/GSE194401_replication/hg38_index/hg38
ALN=$RAW/align; mkdir -p $ALN $S9/results/donor_level/plate_counts
LOGS=$S9/logs/align; mkdir -p $LOGS

run_plate() {
  run=$1; plate=$2
  donor=${plate%%.*}
  fq=$RAW/fastq/${run}_1.fastq.gz
  bmap=$(ls $RAW/barcodes/*_${plate}.SRR_readName_BC_map.txt.gz 2>/dev/null | head -1)
  qc=$S9/results/donor_level/qc_barcodes_${donor}.txt
  [ -f "$qc" ] || { : > $S9/results/donor_level/qc_barcodes_${donor}.empty.txt; qc=$S9/results/donor_level/qc_barcodes_${donor}.empty.txt; }
  if [ -z "$bmap" ]; then echo "NO_BARCODEFILE $plate" >> $LOGS/failed.txt; return 1; fi
  if [ -f $ALN/${plate}.done ]; then return 0; fi
  $BT2 --wrapper basic-0 -p 6 -x $IDX -U $fq --no-unal 2> $LOGS/${plate}.bowtie2.log | \
    python3 $S9/code/step9f_count_donor_peak.py --plate $plate --barcode_map $bmap \
      --qc_set $qc --peaks $S9/results/hits_19.csv --out_prefix $ALN/${plate} \
      2> $LOGS/${plate}.count.log
  rc=$?
  if [ $rc -eq 0 ]; then touch $ALN/${plate}.done; else echo "FAIL $plate rc=$rc" >> $LOGS/failed.txt; fi
}

i=0
tail -n +2 $RAW/ena_run_list.tsv | while IFS=$'\t' read -r run exp plate rest; do
  run_plate $run $plate &
  i=$((i+1))
  if [ $((i % 4)) -eq 0 ]; then wait; fi
done
wait
echo ALL_DONE
ls $ALN/*.done | wc -l
