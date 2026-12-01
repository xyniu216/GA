#!/bin/bash
# Robust chunked downloader (pattern proven on this host for GSE200044):
# - N chunks, W workers staggered, append-mode resume per chunk
# - HTML error-page detection & truncate, per-chunk retry loop
# - state via byte-size verification; safe to re-run (skips complete chunks)
# Usage: pdl3.sh URL OUT SIZE N W
URL="$1"; OUT="$2"; TOTAL="$3"; N="$4"; W="${5:-6}"
CHUNK=$(( (TOTAL + N - 1) / N ))
cd "$(dirname "$OUT")"

worker() {
  local i="$1"
  local S=$((i * CHUNK))
  local E=$(( (i+1) * CHUNK - 1 ))
  [ $E -ge $TOTAL ] && E=$((TOTAL-1))
  local want=$((E - S + 1))
  local f
  f=$(printf "%s.chunk%02d" "$OUT" "$i")
  local attempt have
  for attempt in $(seq 1 60); do
    have=0
    [ -f "$f" ] && have=$(stat -c%s "$f")
    if [ "$have" -eq "$want" ]; then echo "chunk $i complete"; return 0; fi
    if [ "$have" -gt "$want" ]; then echo "chunk $i oversized, truncating"; > "$f"; have=0; fi
    if [ "$have" -gt 0 ] && head -c 200 "$f" | grep -qi "doctype\|<?xml\|<html"; then
      echo "chunk $i bad content, truncating"; > "$f"; have=0
    fi
    local resume=$((S + have))
    if curl -sfS --retry 3 --retry-delay 5 --retry-all-errors --max-time 7200 \
         -r ${resume}-${E} "$URL" >> "$f" 2>/dev/null; then
      have=$(stat -c%s "$f")
      [ "$have" -eq "$want" ] && { echo "chunk $i complete"; return 0; }
    else
      echo "chunk $i attempt $attempt failed; have=$have"; sleep 20
    fi
  done
  echo "chunk $i FAILED"; return 1
}

for i in $(seq 0 $((N-1))); do
  worker "$i" &
  sleep 3
  while [ "$(jobs -rp | wc -l)" -ge "$W" ]; do
    wait -n
  done
done
wait

# verify
ok=1
for i in $(seq 0 $((N-1))); do
  S=$((i * CHUNK)); E=$(( (i+1) * CHUNK - 1 )); [ $E -ge $TOTAL ] && E=$((TOTAL-1))
  f=$(printf "%s.chunk%02d" "$OUT" "$i")
  [ "$(stat -c%s "$f" 2>/dev/null || echo 0)" -ne $((E - S + 1)) ] && { echo "chunk $i incomplete"; ok=0; }
done
[ "$ok" -eq 0 ] && { echo "INCOMPLETE"; exit 1; }

cat $(for i in $(seq 0 $((N-1))); do printf "%s.chunk%02d\n" "$OUT" "$i"; done | sort) > "$OUT"
FINAL=$(stat -c%s "$OUT")
echo "final size: $FINAL (expected $TOTAL)"
[ "$FINAL" -ne "$TOTAL" ] && { echo "SIZE MISMATCH"; exit 1; }
tar -tf "$OUT" > /dev/null && echo "tar integrity OK"
for i in $(seq 0 $((N-1))); do rm -f "$(printf "%s.chunk%02d" "$OUT" "$i")"; done
echo "DOWNLOAD COMPLETE"
