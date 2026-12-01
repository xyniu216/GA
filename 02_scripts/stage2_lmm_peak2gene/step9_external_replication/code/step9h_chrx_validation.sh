#!/bin/bash
# Light chrX/chrY sex-validation pass: first ~8M reads of one plate per donor,
# 2 threads each. Produces donor_level/chrx_validation.csv.
set -u
RAW=/mnt/data/scATCA/01_data/raw/GSE194401
S9=/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step9_external_replication
BT2=/mnt/data/scATCA/software/external_step9/bowtie2-2.5.4-linux-x86_64/bowtie2-align-s
IDX=/mnt/data/scATCA/reference/hg38_genome/GSE194401_replication/hg38_index/hg38
OUT=$S9/results/donor_level
# one representative plate per donor (exists in fastq/)
declare -A P=( [HT1]=HT1.1 [HT2]=HT2.2 [HT3]=HT3.2 [HT4]=HT4.1 [HT5]=HT5.1 [HT6]=HT6.1 [HT7]=HT7.2 [T2D1]=T2D1.1 [T2D2]=T2D2.1 [T2D3]=T2D3.1 [T2D4]=T2D4.1 )
run1() {
  donor=$1; plate=$2
  run=$(awk -F'\t' -v p="$plate" '$3==p{print $1}' $RAW/ena_run_list.tsv)
  fq=$RAW/fastq/${run}_1.fastq.gz
  bmap=$(ls $RAW/barcodes/*_${plate}.SRR_readName_BC_map.txt.gz 2>/dev/null | head -1)
  qc=$OUT/qc_barcodes_${donor}.txt
  [ -f "$qc" ] || { : > $OUT/qc_barcodes_${donor}.empty.txt; qc=$OUT/qc_barcodes_${donor}.empty.txt; }
  gzip -dc $fq | head -n 32000000 | $BT2 --wrapper basic-0 -p 2 -x $IDX -U - --no-unal 2>/dev/null | \
    python3 $S9/code/step9f_count_donor_peak.py --plate $plate --barcode_map $bmap \
      --qc_set $qc --peaks $S9/results/hits_19.csv --out_prefix $OUT/chrxval_${donor}
}
for d in "${!P[@]}"; do run1 $d ${P[$d]} & done
wait
echo "donor,plate,qc_reads,chrY,chrX,frac_chrX,frac_chrY" > $OUT/chrx_validation.csv
for d in "${!P[@]}"; do
  f=$OUT/chrxval_${d}.depth.csv
  [ -f "$f" ] && tail -1 $f | awk -F, -v d=$d '{print d","$2","$3","$4","$5","$5/$3","$4/$3}' >> $OUT/chrx_validation.csv
done
cat $OUT/chrx_validation.csv
