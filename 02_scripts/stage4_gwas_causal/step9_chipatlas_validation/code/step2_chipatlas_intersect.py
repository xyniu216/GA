#!/usr/bin/env python3
"""Intersect ChIP-Atlas BED peaks with target promoters (TSS +/-2kb hg19)
and with the 19 interaction-hit ATAC peak regions; write evidence table."""
import os, pandas as pd

BASE = "/mnt/data/scATCA/02_scripts/stage4_gwas_causal/step9_chipatlas_validation"
RES = f"{BASE}/results"
TARGETS = ["ABCB9", "ARHGEF3", "C9orf3", "RXRA"]

gloc = pd.read_csv("/mnt/data/scATCA/software/magma_pkg/build37/NCBI37.3.gene.loc",
                   sep="\t", header=None, names=["gid", "chr", "s", "e", "strand", "symbol"])
prom = {}
for g in TARGETS:
    r = gloc[gloc.symbol == g].iloc[0]
    tss = int(r.s) if r.strand == 1 else int(r.e)
    prom[g] = (int(r.chr), tss - 2000, tss + 2000)

exp = pd.read_csv(f"{RES}/chipatlas_experiments_final.csv")
rows = []
for _, x in exp.iterrows():
    f = f"{RES}/bed/{x.exp}.10.bed"
    if not os.path.exists(f) or os.path.getsize(f) == 0:
        continue
    bed = pd.read_csv(f, sep="\t", header=None, low_memory=False)
    bed.columns = ["chr", "s", "e", "id", "score", "strand",
                   "signal", "pval", "qval", "peak"][:bed.shape[1]]
    bed["chrN"] = pd.to_numeric(bed.chr.str.replace("chr", "", regex=False), errors="coerce")
    for g, (c, ps, pe) in prom.items():
        ov = bed[(bed.chrN == c) & (bed.s < pe) & (bed.e > ps)]
        if len(ov):
            rows.append(dict(target=g, antigen=x.antigen, cell_type=x.cell_type,
                             exp=x.exp, n_peaks_promoter=len(ov),
                             best_qval=ov.qval.min(), region=f"{c}:{ps}-{pe}"))
out = pd.DataFrame(rows)
out.to_csv(f"{RES}/chipatlas_promoter_evidence.csv", index=False)
print("promoter hits:", len(out))
if len(out):
    print(out.sort_values(["target", "antigen"]).to_string())

# summary matrix target x antigen
if len(out):
    piv = out.pivot_table(index="target", columns="antigen", values="exp",
                          aggfunc="count", fill_value=0)
    piv.to_csv(f"{RES}/chipatlas_evidence_matrix.csv")
    print(piv)
