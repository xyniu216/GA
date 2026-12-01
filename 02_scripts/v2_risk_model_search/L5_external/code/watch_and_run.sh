#!/bin/bash
# Safety-net pipeline: waits for GSE273594_RAW.tar, then extract -> census -> predict
# -> figures. flock-serialized so a sibling agent cannot double-run heavy stages.
set -u
exec 9>/tmp/l5_watch.lock
flock -n 9 || { echo "[watcher] $(date) another watcher holds the lock; exiting"; exit 0; }
DATA=/mnt/data/scATCA/01_data/external_datasets/GSE273594
BASE=/mnt/data/scATCA/02_scripts/v2_risk_model_search/L5_external
PY=/mnt/data/scATCA/software/venv_scarlink/bin/python

for i in $(seq 1 720); do
  [ -s "$DATA/GSE273594_RAW.tar" ] && break
  sleep 30
done
[ -s "$DATA/GSE273594_RAW.tar" ] || { echo "[watcher] $(date) tar never appeared"; exit 1; }
sleep 10
SZ=$(stat -c%s "$DATA/GSE273594_RAW.tar")
echo "[watcher] $(date) RAW.tar size $SZ"
[ "$SZ" -ne 763934720 ] && { echo "size mismatch"; exit 1; }

cd "$DATA"
if [ ! -d GSM8433394 ]; then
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
  exec 8>/tmp/l5_census.lock
  flock -w 10 8 || { echo "[watcher] census locked elsewhere; assuming sibling runs it"; }
  if [ ! -s "$BASE/results/l5_census.csv" ]; then
    echo "[census] $(date)"
    "$PY" "$BASE/code/l5_census_features.py" > "$BASE/logs/l5_census.log" 2>&1 \
      || { echo "census FAILED"; tail -30 "$BASE/logs/l5_census.log"; exit 1; }
  fi
fi
if [ ! -s "$BASE/results/l5_external.csv" ]; then
  echo "[predict] $(date)"
  "$PY" "$BASE/code/l5_predict.py" > "$BASE/logs/l5_predict.log" 2>&1 \
    || { echo "predict FAILED"; tail -30 "$BASE/logs/l5_predict.log"; exit 1; }
fi
if [ ! -s "$BASE/figures/fig1_score_distribution.png" ]; then
  echo "[figures] $(date)"
  "$PY" "$BASE/code/make_figures.py" > "$BASE/logs/l5_figures.log" 2>&1 \
    || { echo "figures FAILED"; tail -30 "$BASE/logs/l5_figures.log"; exit 1; }
fi
echo "[done] $(date)"
