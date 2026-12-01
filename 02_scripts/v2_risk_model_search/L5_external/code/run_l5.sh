#!/bin/bash
# L5 driver: extract GSE273594 RAW.tar, organize per-GSM dirs, run census+features,
# frozen-model prediction, figures. Safe to re-run (skips existing stages).
set -euo pipefail
DATA=/mnt/data/scATCA/01_data/external_datasets/GSE273594
BASE=/mnt/data/scATCA/02_scripts/v2_risk_model_search/L5_external
PY=/mnt/data/scATCA/software/venv_scarlink/bin/python

cd "$DATA"
if [ -f GSE273594_RAW.tar ] && [ ! -d GSM8433394 ]; then
  echo "[extract] GSE273594_RAW.tar"
  tar -xf GSE273594_RAW.tar
  for f in GSM*_*.h5; do
    gsm="${f%%_*}"
    mkdir -p "$gsm"
    mv "$f" "$gsm/"
  done
fi
ls -d "$DATA"/GSM8433* | head

cd "$BASE/code"
echo "[stage 1] census + features"
"$PY" l5_census_features.py
echo "[stage 2] frozen-model prediction + AUC/calibration"
"$PY" l5_predict.py
echo "[stage 3] figures"
"$PY" make_figures.py
echo "ALL DONE"
