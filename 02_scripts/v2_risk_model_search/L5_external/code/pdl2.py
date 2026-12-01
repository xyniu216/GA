#!/usr/bin/env python3
"""Robust parallel HTTP downloader with per-chunk resume and state file.

Usage: pdl2.py URL OUT SIZE NCHUNK
State: OUT.part.N (data) + OUT.state.json (verified sizes). Re-runnable.
"""
import json
import os
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor

URL, OUT, SIZE, N = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
WORKERS = int(sys.argv[5]) if len(sys.argv) > 5 else 12
CHUNK = (SIZE + N - 1) // N
STATE = OUT + ".state.json"
state = json.load(open(STATE)) if os.path.exists(STATE) else {}


def chunk_range(i):
    s = i * CHUNK
    e = min(s + CHUNK - 1, SIZE - 1)
    return s, e


def verified(i):
    return state.get(str(i)) == chunk_range(i)[1] - chunk_range(i)[0] + 1


def download_chunk(i):
    s, e = chunk_range(i)
    want = e - s + 1
    part = f"{OUT}.part.{i}"
    have = os.path.getsize(part) if os.path.exists(part) else 0
    if have > want:  # corrupt, restart chunk
        os.remove(part)
        have = 0
    for attempt in range(200):
        if have >= want:
            break
        r = subprocess.run(
            ["curl", "-fsSL", "--retry", "5", "--retry-all-errors", "--retry-delay", "5",
             "--max-time", "3600", "-C", "-", "-r", f"{s}-{e}", "-o", part, URL])
        have = os.path.getsize(part) if os.path.exists(part) else 0
        if r.returncode != 0:
            time.sleep(min(60, 5 * attempt + 5))
    ok = have == want
    if ok:
        state[str(i)] = want
        json.dump(state, open(STATE, "w"))
    return i, ok


todo = [i for i in range(N) if not verified(i)]
print(f"{len(todo)}/{N} chunks to download", flush=True)
with ThreadPoolExecutor(max_workers=4) as ex:
    for i, ok in ex.map(download_chunk, todo):
        print(f"chunk {i}: {'OK' if ok else 'FAIL'}", flush=True)

if all(verified(i) for i in range(N)):
    with open(OUT, "wb") as w:
        for i in range(N):
            with open(f"{OUT}.part.{i}", "rb") as r:
                while True:
                    b = r.read(1 << 24)
                    if not b:
                        break
                    w.write(b)
    for i in range(N):
        os.remove(f"{OUT}.part.{i}")
    os.remove(STATE)
    print("ASSEMBLED", OUT, os.path.getsize(OUT), flush=True)
else:
    print("INCOMPLETE - rerun to resume", flush=True)
    sys.exit(1)
