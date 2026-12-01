#!/usr/bin/env python3
"""ChIP-Atlas evidence collection for stage6 priority targets.
Filter experimentList (hg19) for islet/pancreas-relevant cell types and key TFs,
download per-experiment BED peaks (Q<1E-10), intersect with target gene promoters
(TSS +/-2kb, hg19) and with the 19 interaction-hit ATAC peak regions."""
import os, sys, subprocess, csv, pandas as pd

BASE = "/mnt/data/scATCA/02_scripts/stage4_gwas_causal/step9_chipatlas_validation"
RES = f"{BASE}/results"
os.makedirs(f"{RES}/bed", exist_ok=True)

TARGETS = ["ABCB9", "ARHGEF3", "C9orf3", "RXRA"]   # top of stage6 priority_target_list.csv
TF_ANTIGENS = ["PDX1", "MAFA", "NKX6-1", "NKX6.1", "FOXA2", "RFX6", "NEUROD1",
               "RXRA", "HNF4A", "HNF1A", "CTCF", "FOXA1", "TCF7L2", "ISL1"]

# gene promoters from NCBI37.3.gene.loc (symbol, chr, start, end); use TSS = start if strand + else end
gloc = pd.read_csv("/mnt/data/scATCA/software/magma_pkg/build37/NCBI37.3.gene.loc",
                   sep="\t", header=None, names=["gid", "chr", "s", "e", "strand", "symbol"])
prom = {}
for g in TARGETS:
    row = gloc[gloc.symbol == g]
    if len(row) == 0:
        continue
    r = row.iloc[0]
    tss = r.s if r.strand == 1 else r.e
    prom[g] = (int(r.chr), max(1, int(tss) - 2000), int(tss) + 2000)
print("promoters:", prom)

rows = []
with open(f"{RES}/experimentList_hg_all.tab") as fh:
    for r in csv.reader(fh, delimiter="\t"):
        if len(r) < 9 or r[1] != "hg19":
            continue
        rows.append(r[:9])
el = pd.DataFrame(rows, columns=["exp", "genome", "type_class", "antigen", "ct_class",
                                 "cell_type", "ct_desc", "log", "title"])
mask = el.cell_type.str.contains("pancrea|islet|beta|endocrine", case=False, na=False) | \
       el.ct_desc.str.contains("pancrea|islet|beta|endocrine", case=False, na=False)
sub = el[mask & el.antigen.isin(TF_ANTIGENS)]
print("candidate experiments:", len(sub))
sub.to_csv(f"{RES}/chipatlas_candidate_experiments.csv", index=False)
print(sub[["exp", "antigen", "cell_type"]].head(30).to_string())

# also any-cell-type experiments for these antigens (fallback, top used cell types)
sub_all = el[el.antigen.isin(TF_ANTIGENS)]
print("all-cell experiments for antigens:", len(sub_all))
sub_all.to_csv(f"{RES}/chipatlas_antigen_experiments.csv", index=False)
