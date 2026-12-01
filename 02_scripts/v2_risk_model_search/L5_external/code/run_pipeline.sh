#!/bin/bash
# L5 unattended pipeline: gentle download -> extract -> census+features -> predict -> figures.
# Safe to relaunch: flock prevents duplicates; each stage skips if its outputs exist.
set -u
exec 9>/tmp/l5_pipeline.lock
flock -n 9 || { echo "another L5 pipeline instance is running"; exit 0; }

DATA=/mnt/data/scATCA/01_data/external_datasets/GSE273594
BASE=/mnt/data/scATCA/02_scripts/v2_risk_model_search/L5_external
PY=/mnt/data/scATCA/software/venv_scarlink/bin/python
URL="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE273nnn/GSE273594/suppl/GSE273594_RAW.tar"
SIZE=763934720

cd "$DATA"
if [ ! -d GSM8433394 ]; then
  if [ ! -s GSE273594_RAW.tar ]; then
    echo "[dl] $(date) downloading RAW.tar gently (16 ranges, conc 3)"
    bash "$BASE/code/pdl2.sh" "$URL" GSE273594_RAW.tar "$SIZE" 16 3 || exit 1
  fi
  echo "[extract] $(date)"
  tar -xf GSE273594_RAW.tar || exit 1
  for f in GSM*_*.h5; do
    gsm="${f%%_*}"
    mkdir -p "$gsm"
    mv "$f" "$gsm/"
  done
fi
ls -d "$DATA"/GSM8433*/ | wc -l

if [ ! -s "$BASE/results/l5_census.csv" ]; then
  echo "[census] $(date)"
  "$PY" "$BASE/code/l5_census_features.py" > "$BASE/logs/l5_census.log" 2>&1 || { echo "census FAILED"; tail -20 "$BASE/logs/l5_census.log"; exit 1; }
fi
echo "[predict] $(date)"
"$PY" "$BASE/code/l5_predict.py" > "$BASE/logs/l5_predict.log" 2>&1 || { echo "predict FAILED"; tail -20 "$BASE/logs/l5_predict.log"; exit 1; }
echo "[figures] $(date)"
"$PY" "$BASE/code/make_figures.py" > "$BASE/logs/l5_figures.log" 2>&1 || { echo "figures FAILED"; tail -20 "$BASE/logs/l5_figures.log"; exit 1; }
echo "[done] $(date)"
