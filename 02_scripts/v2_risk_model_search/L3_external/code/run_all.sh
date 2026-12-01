#!/bin/bash
# Align + count all GSE194401 plates (2 workers x 4 threads, nice 10).
# Resumable: skips plates with an existing results/counts/<plate>.npz.
set -u
RAW=/mnt/data/scATCA/01_data/raw/GSE194401
BASE=/mnt/data/scATCA/02_scripts/v2_risk_model_search/L3_external
CODED=$BASE/data/coded_maps
PY=/root/scdrs_venv/bin/python
CODE=$BASE/code/count_plate.py
WORKERS=${WORKERS:-2}
THREADS=${THREADS:-4}

run_one() {
  plate=$1
  srr=$(awk -F'\t' -v p="$plate" '$3==p{print $1}' $RAW/ena_run_list.tsv)
  [ -z "$srr" ] && { echo "NO_SRR $plate"; return 1; }
  [ -f "$BASE/results/counts/${plate}.npz" ] && { echo "SKIP $plate"; return 0; }
  fq=$RAW/fastq/${srr}_1.fastq.gz
  map=$(ls $RAW/barcodes/GSM[0-9]*_${plate}.SRR_readName_BC_map.txt.gz 2>/dev/null | head -1)
  [ -f "$fq" ] || { echo "NO_FQ $plate ($srr)"; return 1; }
  [ -f "$map" ] || { echo "NO_MAP $plate"; return 1; }
  nice -n 10 $PY $CODE --srr $srr --plate "$plate" --fastq "$fq" --map "$map" \
      --coded $CODED/${plate}.coded.npz --outdir $BASE/results/counts \
      --threads $THREADS > $BASE/logs/count_${plate}.log 2>&1
  echo "RC=$? $plate"
}
export -f run_one
export RAW BASE PY CODE CODED THREADS

plates=$(awk -F'\t' 'NR>1{print $3}' $RAW/ena_run_list.tsv)
echo "$plates" | xargs -P $WORKERS -I{} bash -c 'run_one "$@"' _ {} | tee $BASE/logs/run_all.log
echo ALL_PLATES_FINISHED
