#!/usr/bin/env python3
# =====================================================================
# Second-dataset generality check (GSE200044 multiome, 12 donors,
# 22,619 beta cells, ATAC tiles + real RNA measured on the SAME cells).
#
# For each of the 63 candidate pair genes:
#   - compute Signac-style GeneActivity from the 1,478 ATAC tiles
#     (gene body + 2 kb upstream window per GENCODE annotation)
#   - identify the dominant in-window tile (max accessibility variance)
#   - per condition (ND/T2D x M/F), fit at CELL level:
#       GA  ~ tile_accessibility     (proxy axis)
#       RNA ~ tile_accessibility     (measured axis, same cells)
#     and record residual SD + slope for both.
# If the near-saturation mechanism is general, GA fits show collapsed
# residual SD where real-RNA fits on identical cells do not.
# =====================================================================
import numpy as np, pandas as pd, scanpy as sc
from scipy.io import mmread
from scipy.sparse import csr_matrix, diags
import csv, os

BASE = "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene"
RES = f"{BASE}/step4_accessibility_recalc/results"
os.makedirs(RES, exist_ok=True)

# ---- load ----
a = sc.read_h5ad(f"{BASE}/step5_scarlink/results/scatac_12donor.h5ad")
X = csr_matrix(a.X) if not isinstance(a.X, csr_matrix) else a.X
cells = np.array(a.obs_names)
obs = a.obs.copy()
tiles = np.array(a.var_names)
print("ATAC:", X.shape)

rna = mmread(f"{BASE}/step5_scarlink/results/rna_counts_cells_by_genes.mtx").tocsr()
genes_all = open(f"{BASE}/step5_scarlink/results/rna_genes.txt").read().split()
cp = list(csv.DictReader(open(f"{BASE}/step1_model_comparison/results/candidate_pairs.csv")))
pair_genes = sorted(set(c["gene"] for c in cp))
gidx = {g: i for i, g in enumerate(genes_all) if g in pair_genes}
R = rna[:, [gidx[g] for g in pair_genes]]
print("RNA subset:", R.shape)

# per-cell library sizes
lib_atac = np.asarray(X.sum(1)).ravel()
lib_rna = np.asarray(R.sum(1)).ravel()
scale_a = diags(1e4 / np.maximum(lib_atac, 1))
scale_r = diags(1e4 / np.maximum(lib_rna, 1))
acc_norm = np.log1p((scale_a @ X).toarray())
rna_norm = np.log1p((scale_r @ R).toarray())

# gene annotation windows
ann = pd.read_csv("/mnt/data/scATCA/02_scripts/stage5_tf_network/step6_celloracle/results/gene_annotation_bed.csv")

def parse_tile(t):
    c, rest = t.split(":")
    s, e = rest.split("-")
    return c, int(s), int(e)

tchrom = np.array([parse_tile(t)[0] for t in tiles])
tmid = np.array([(parse_tile(t)[1] + parse_tile(t)[2]) // 2 for t in tiles])

conds = (obs["disease"].astype(str) + "_" + obs["sex"].astype(str)).values
cond_levels = ["ND_F", "ND_M", "T2D_F", "T2D_M"]

rows = []
for gi, gene in enumerate(pair_genes):
    g = ann[ann["gene"] == gene]
    if len(g) == 0:
        continue
    g = g.iloc[0]
    if g["chr"] not in set(tchrom):
        continue
    # window: gene body + 2kb upstream (strand-aware; gencode bed here has no strand -> use both flanks 2kb)
    lo, hi = g["start"] - 2000, g["end"] + 2000
    inw = np.where((tchrom == g["chr"]) & (tmid >= lo) & (tmid <= hi))[0]
    if len(inw) == 0:
        continue
    ga = np.log1p(np.expm1(acc_norm[:, inw]).sum(1))  # sum raw-scale then re-log (Signac-style aggregate)
    # dominant tile by variance
    tv = acc_norm[:, inw].var(0)
    dom = inw[int(np.argmax(tv))]
    x_acc = acc_norm[:, dom]
    y_rna = rna_norm[:, gi]
    for cl in cond_levels:
        m = conds == cl
        if m.sum() < 50:
            continue
        xa, ga_y, rna_y = x_acc[m], ga[m], y_rna[m]
        # GA fit
        A = np.vstack([xa, np.ones_like(xa)]).T
        bg, res_g, *_ = np.linalg.lstsq(A, ga_y, rcond=None)
        rg = ga_y - A @ bg
        # RNA fit
        br, res_r, *_ = np.linalg.lstsq(A, rna_y, rcond=None)
        rr = rna_y - A @ br
        rows.append(dict(gene=gene, condition=cl, n_cells=int(m.sum()),
                         dom_tile=tiles[dom], n_window_tiles=len(inw),
                         ga_slope=bg[0], ga_resid_sd=float(rg.std()),
                         rna_slope=br[0], rna_resid_sd=float(rr.std()),
                         ga_expr_sd=float(ga_y.std()), rna_expr_sd=float(rna_y.std())))

df = pd.DataFrame(rows)
df.to_csv(f"{RES}/gse200044_ga_vs_rna_diagnostics.csv", index=False)
print("\ngenes covered:", df.gene.nunique(), "| rows:", len(df))
print("\nmedian resid_sd by axis (per condition):")
print(df.groupby("condition")[["ga_resid_sd", "rna_resid_sd"]].median())
print("\nGA fits with resid_sd < 0.05:", (df.ga_resid_sd < 0.05).sum(), "/", len(df))
print("RNA fits with resid_sd < 0.05:", (df.rna_resid_sd < 0.05).sum(), "/", len(df))
print("\nslope correlation (GA vs RNA, per condition):")
for cl in cond_levels:
    s = df[df.condition == cl]
    if len(s) > 3:
        print(f"  {cl}: r = {np.corrcoef(s.ga_slope, s.rna_slope)[0,1]:.3f} (n={len(s)})")
