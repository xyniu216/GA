#!/bin/bash
# exit when 46 npz exist or driver dead
while true; do
  n=$(ls results/counts/*.npz 2>/dev/null | wc -l)
  if [ "$n" -ge 46 ]; then echo "ALL_46_DONE"; exit 0; fi
  if ! ps -p 23937 >/dev/null 2>&1; then echo "DRIVER_DEAD n=$n"; exit 1; fi
  sleep 30
done
