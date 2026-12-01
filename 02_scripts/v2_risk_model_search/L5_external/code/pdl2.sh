#!/bin/bash
# validated parallel range downloader: pdl2.sh URL OUT SIZE NCHUNK CONC
set -u
URL="$1"; OUT="$2"; SIZE="$3"; N="${4:-16}"; CONC="${5:-4}"
CHUNK=$(( (SIZE + N - 1) / N ))
P="${OUT}.part"

fetch_one() {
  local i=$1 S E EXP tries=0
  S=$((i * CHUNK)); E=$((S + CHUNK - 1)); [ $E -ge $SIZE ] && E=$((SIZE - 1))
  EXP=$((E - S + 1))
  [ $EXP -le 0 ] && return 0
  while true; do
    local cur=0
    [ -f "$P.$i" ] && cur=$(stat -c %s "$P.$i")
    if [ "$cur" -eq "$EXP" ] && [ "$(head -c 1 "$P.$i")" != "<" ]; then
      echo "part $i OK ($cur)"; return 0
    fi
    rm -f "$P.$i"
    curl -sL --max-time 3600 -r "$S-$E" -o "$P.$i" "$URL"
    cur=$(stat -c %s "$P.$i" 2>/dev/null || echo 0)
    if [ "$cur" -eq "$EXP" ] && [ "$(head -c 1 "$P.$i")" != "<" ]; then
      echo "part $i done ($cur)"
      return 0
    fi
    rm -f "$P.$i"; tries=$((tries+1)); echo "part $i retry $tries"; sleep 15
  done
}

i=0
while [ $i -lt $N ]; do
  for j in $(seq 1 $CONC); do
    [ $i -lt $N ] || break
    fetch_one $i &
    i=$((i+1))
  done
  wait
done
cat $(for k in $(seq 0 $((N-1))); do [ -f "$P.$k" ] && echo "$P.$k"; done | sort -t. -k3 -n) > "$OUT"
rm -f "$P".*
ls -la "$OUT"
