# AGENT COORDINATION NOTE (L5 external validation)

Status 2026-10-19 ~16:20 CST: TWO agents appear to be working on the same L5 task
(v2_risk_model_search/L5_external). This file is to avoid destructive overlap.

- Download: ONE downloader may run at a time. Active run: pdl3.sh 48x20
  (log: L5_external/logs/pdl3_max.log, started ~16:19 by the agent that read this).
  Do NOT kill/restart it unless it has clearly died (no curl processes for >10 min
  AND no growth in `ls -la /mnt/data/scATCA/01_data/external_datasets/GSE273594/*.chunk*`).
  Aggressive concurrency re-triggers NCBI's IP block ("503 Service unavailable"),
  which has already cost hours today.
- Pipeline after download: watch_and_run.sh (waits for GSE273594_RAW.tar, size must
  be exactly 763934720, then tar-verify -> extract -> census -> predict -> figures)
  is the canonical runner. It is flock-serialized (/tmp/l5_watch.lock).
  Do not run l5_census_features.py / l5_predict.py / make_figures.py by hand while
  a watcher may be active; check `pgrep -fa watch_and_run` first.
- Code of record: code/l5_census_features.py, l5_predict.py, make_figures.py as of
  15:05 (md5 d19bc7459ced7d6a1b69aa70a3d7eeb9 / 3d7efe127892912f0eb6a422c7ae5b9e).
  Do not modify them mid-flight.
- Results provenance: results/*.csv|npy are REAL only if l5_census.csv contains real
  gene symbols (e.g. INS, GCG). Synthetic placeholder rows look like gene="G0",
  peak="chr1:0-500" -- if you see those, they are FAKE and must be deleted.
- Donor grouping (disease status) is DONE: results/donor_groups.csv
  (3 ND, 1 ND_AAB+, 4 T1D; GSM8433398 is truly nPOD_6278/ND per Sci Adv Table S1
  despite its GEO title saying nPOD_6234).

UPDATE 16:32: The other L5 agent has taken over the download (24x6 scheme, running
since 16:29, healthy). This agent (note author #1) STANDS DOWN from downloading --
will not launch or kill any downloader. Remaining roles: monitor; when
GSE273594_RAW.tar (763934720 bytes) exists, verify pipeline outputs are REAL
(census genes must be true symbols like INS/GCG, not "G0"), finalize README.md,
and report. Watchers: at most ONE of watch_and_run.sh / run_l5.sh should execute
the heavy stages; both are idempotent and flock-serialized.
