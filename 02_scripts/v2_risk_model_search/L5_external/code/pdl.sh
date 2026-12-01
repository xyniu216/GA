#!/bin/bash
# parallel range download: pdl.sh URL OUTFILE SIZE NCHUNK
# idempotent: skips chunks whose part file is already complete; retries corrupt ones.
set -u
URL="$1"; OUT="$2"; SIZE="$3"; N="${4:-16}"
CHUNK=$(( (SIZE + N - 1) / N ))
pids=()
for i in $(seq 0 $((N-1))); do
  S=$((i * CHUNK)); E=$((S + CHUNK - 1))
  [ $E -ge $SIZE ] && E=$((SIZE - 1))
  [ $S -gt $E ] && break
  WANT=$((E - S + 1))
  PART="$OUT.part.$i"
  if [ -f "$PART" ] && [ "$(stat -c%s "$PART")" -eq "$WANT" ]; then
    continue
  fi
  rm -f "$PART"
  (
    for try in 1 2 3 4 5 6 7 8 9 10; do
      curl -fsSL --retry 10 --retry-all-errors --retry-delay 5 --max-time 7200 \
        -r "$S-$E" -o "$PART" "$URL" && break
      sleep 10
    done
  ) &
  pids+=($!)
done
for p in "${pids[@]:-}"; do [ -n "$p" ] && wait "$p"; done
for i in $(seq 0 $((N-1))); do
  S=$((i * CHUNK)); E=$((S + CHUNK - 1))
  [ $E -ge $SIZE ] && E=$((SIZE - 1))
  [ $S -gt $E ] && break
  WANT=$((E - S + 1))
  if [ "$(stat -c%s "$OUT.part.$i" 2>/dev/null || echo 0)" -ne "$WANT" ]; then
    echo "CHUNK $i INCOMPLETE"; exit 1
  fi
done
cat $(ls "$OUT".part.* | sort -t. -k3 -n) > "$OUT"
rm -f "$OUT".part.*
ls -la "$OUT"
