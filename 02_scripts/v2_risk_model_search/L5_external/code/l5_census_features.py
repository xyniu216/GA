"""L5 external validation (disease transfer): census + features on GSE273594.

Dataset: nPOD T1D-progression pancreas 10x multiome (8 donors: ND / ND AAB+ / T1D),
GSE273594 (snATAC-seq counterpart of GSE273598), Science Advances 2025 (ady0080).

Grain = donor (each GSM = one library = one donor), mirroring the donor-level
training labels of the islet census.  A secondary sensitivity uses
donor x cell-type groups (>= MIN_CELLS cells).

Pipeline (identical conventions to step4c_cross_cohort_pbmc + run_pbmc_external):
  pair universe = all (gene, peak-in-GA-window) pairs of the donor's own peak set
                  (capped at MAX_PAIRS_PER_DONOR, seed 42)
  GA raw        = sum of raw counts of window peaks; log1p(CPM x1e6) per cell
  label         = per (donor, pair): OLS GA ~ accessibility (cell-level log1p CPM),
                  resid_sd; saturated = resid_sd < 0.05
  7 base features per (donor, pair) within the donor's cells:
      acc_sparsity     fraction of cells with zero raw focal-peak count
      ga_sd            SD(ddof=1) of GA log1p(CPM) within donor cells
      focal_share_raw  mean over cells of acc_raw / max(win_raw, 1)
      CAI              mean |r| among window peaks (cap 50, per-gene seed 42)
      n_window_peaks   uncapped window peak count
      gene_len         window span (first reduced range, already +/-2 kb in TSV)
      acc_tot          donor mean of win_raw
  -> common.build_features(FEAT_SETS['C_extended']) = 18 columns, frozen model predicts.

Outputs (results/):
  l5_census.csv        census rows with labels (gene, peak, donor, group, resid_sd, r2, slope, n_cells)
  l5_features.csv      7 base features per census row
  l5_features_C.npy    18-column matrix, row-aligned with l5_census.csv
"""
import os
import sys
import time
import json

import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

sys.path.insert(0, "/mnt/data/scATCA/02_scripts/v2_risk_model_search/code")
from common import FEAT_SETS, build_features, SEED  # noqa: E402

BASE = "/mnt/data/scATCA/02_scripts/v2_risk_model_search/L5_external"
DATA = "/mnt/data/scATCA/01_data/external_datasets/GSE273594"
GENE_TSV = "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step4c_cross_cohort_pbmc/results/gencode_v19_hg38_gene_regions.tsv"
RES = os.path.join(BASE, "results")

MAX_PAIRS_PER_DONOR = 250_000
MAX_CELLS_PER_DONOR = 8_000
MIN_CELLS_GROUP = 300
NEAR_SAT_SD = 0.05
QC = dict(rna_umi_min=300, rna_umi_max=30_000,
          atac_frag_min=1_000, atac_frag_max=150_000)

# donor -> GSM mapping (library id MM_*_ATAC in parentheses)
# donor ids per Table S1 (ady0080); note GSM8433398 is titled "nPOD_6234" on GEO
# but its multiome library MM_656 belongs to donor nPOD_6278 per Table S1 -> use 6278.
DONORS = {
    "nPOD_6229": "GSM8433394", "nPOD_6375": "GSM8433395", "nPOD_6362": "GSM8433396",
    "nPOD_6220": "GSM8433397", "nPOD_6278": "GSM8433398", "nPOD_6228": "GSM8433399",
    "nPOD_6236": "GSM8433400", "nPOD_6267": "GSM8433401",
}

MARKERS = {
    "Beta": ["INS", "IAPP", "PDX1"],
    "Alpha": ["GCG", "IRX2"],
    "Delta": ["SST", "LEMD3"],
    "PP": ["PPY", "ARX"],
    "Acinar": ["PRSS1", "CPA1", "CELA3A"],
    "Ductal": ["KRT19", "SLC4A4", "CFTR"],
    "Endothelial": ["PECAM1", "VWF"],
    "Stellate": ["COL1A1", "PDGFRB"],
    "T cell": ["CD3D", "CD3E"],
    "Macrophage": ["CD68", "LST1"],
    "Mast": ["TPSAB1", "CPA3"],
}


def log1p_cpm(mat):
    lib = np.asarray(mat.sum(axis=0)).ravel()
    lib[lib == 0] = 1.0
    out = (mat * sp.diags(1e6 / lib)).tocsr()
    out.data = np.log1p(out.data)
    return out


def load_donor(gsmdir, t0):
    h5 = os.path.join(gsmdir, [f for f in os.listdir(gsmdir) if f.endswith(".h5")][0])
    adata = sc.read_10x_h5(h5, gex_only=False)
    rna = adata[:, adata.var["feature_types"] == "Gene Expression"].copy()
    atac = adata[:, adata.var["feature_types"] == "Peaks"].copy()
    shared = rna.obs_names.intersection(atac.obs_names)
    rna, atac = rna[shared].copy(), atac[shared].copy()
    # QC on the raw matrix (GEO ships raw_feature_bc_matrix.h5)
    rna_umi = np.asarray(rna.X.sum(axis=1)).ravel()
    atac_fr = np.asarray(atac.X.sum(axis=1)).ravel()
    keep = ((rna_umi >= QC["rna_umi_min"]) & (rna_umi <= QC["rna_umi_max"]) &
            (atac_fr >= QC["atac_frag_min"]) & (atac_fr <= QC["atac_frag_max"]))
    rna, atac = rna[keep].copy(), atac[keep].copy()
    n = rna.shape[0]
    if n > MAX_CELLS_PER_DONOR:
        rng = np.random.default_rng(SEED)
        sub = np.sort(rng.choice(n, MAX_CELLS_PER_DONOR, replace=False))
        rna, atac = rna[sub].copy(), atac[sub].copy()
    print(f"  cells kept {rna.shape[0]} (QC {keep.mean():.3f} of {len(keep)}), "
          f"peaks {atac.shape[1]} ({time.time()-t0:.0f}s)", flush=True)
    return rna, atac


def annotate(rna):
    rna.var_names_make_unique()
    upper = rna.var_names.str.upper()
    scores = {}
    for ct, mks in MARKERS.items():
        lst = [np.where(upper == m)[0] for m in mks if (upper == m).any()]
        if not lst:
            continue
        idx = np.concatenate(lst)
        sub = rna.X[:, idx]
        sub = sub.toarray() if sp.issparse(sub) else sub
        scores[ct] = np.log1p(sub.mean(axis=1))
    scdf = pd.DataFrame(scores, index=rna.obs_names)
    maxct, maxsc = scdf.idxmax(axis=1), scdf.max(axis=1)
    return pd.Categorical(np.where(maxsc > 0, maxct, "Other"))


def build_ga(atac, gene_tsv):
    """Gene-peak incidence A (genes x peaks) on the donor's own peak set."""
    peak_names = atac.var_names.to_numpy()
    parts = pd.DataFrame([p.replace(":", "-").split("-") for p in peak_names],
                         columns=["chr", "start", "end"])
    parts["start"] = parts["start"].astype(int)
    parts["end"] = parts["end"].astype(int)
    gt = gene_tsv[gene_tsv["chr"].isin(parts["chr"].unique())]
    gene_names = np.sort(gt["gene_name"].unique())
    gidx = {g: i for i, g in enumerate(gene_names)}
    gi, pj = [], []
    for chrom in parts["chr"].unique():
        pk = parts[parts["chr"] == chrom].sort_values("start")
        gn = gt[gt["chr"] == chrom]
        ps, pe, pidx = pk["start"].to_numpy(), pk["end"].to_numpy(), pk.index.to_numpy()
        for _, row in gn.iterrows():
            lo = max(np.searchsorted(pe, row["start"], side="right") - 1, 0)
            hi = np.searchsorted(ps, row["end"], side="left")
            if hi <= lo:
                continue
            gi.extend([gidx[row["gene_name"]]] * (hi - lo))
            pj.extend(pidx[lo:hi].tolist())
    A = sp.csr_matrix((np.ones(len(gi), dtype=np.int8), (gi, pj)),
                      shape=(len(gene_names), len(parts)))
    return A, gene_names, parts


def census_fits(ga_norm, atac_norm, A, gene_names, peak_names, rng,
                max_pairs=MAX_PAIRS_PER_DONOR):
    """Vectorized OLS GA ~ accessibility per pair over all cells of the donor.
    Computed in blocks to keep the dense (cells x block) slabs small."""
    A_coo = A.tocoo()
    n_pairs = A.nnz
    if n_pairs > max_pairs:
        sel = np.sort(rng.choice(n_pairs, max_pairs, replace=False))
        pg, pp = A_coo.row[sel], A_coo.col[sel]
    else:
        pg, pp = A_coo.row, A_coo.col
    ga_d = ga_norm.toarray().astype(np.float32)
    at_d = atac_norm
    n_c = ga_d.shape[0]
    BLOCK = 5000
    out = {k: [] for k in ("resid_sd", "r2", "slope", "ok")}
    for s in range(0, len(pg), BLOCK):
        g_b, p_b = pg[s:s + BLOCK], pp[s:s + BLOCK]
        X = np.asarray(at_d[:, p_b].todense(), dtype=np.float32)
        Y = ga_d[:, g_b]
        xbar = X.mean(axis=0); ybar = Y.mean(axis=0)
        xc = X - xbar; yc = Y - ybar
        sxx = (xc * xc).sum(axis=0); syy = (yc * yc).sum(axis=0); sxy = (xc * yc).sum(axis=0)
        ok = (sxx > 1e-10) & (syy > 1e-10)
        slope = np.where(ok, sxy / np.where(sxx > 0, sxx, 1), np.nan)
        r = np.where(ok, sxy / np.sqrt(np.where(sxx * syy > 0, sxx * syy, 1)), np.nan)
        resid = yc - xc * slope
        rsd = np.sqrt((resid * resid).sum(axis=0) / max(n_c - 2, 1))
        out["resid_sd"].append(rsd); out["r2"].append(r ** 2)
        out["slope"].append(slope); out["ok"].append(ok)
    resid_sd = np.concatenate(out["resid_sd"])
    r2 = np.concatenate(out["r2"])
    slope = np.concatenate(out["slope"])
    ok = np.concatenate(out["ok"])
    df = pd.DataFrame({"gene": gene_names[pg], "peak": peak_names[pp],
                       "n_cells": n_c, "resid_sd": resid_sd, "r2": r2,
                       "slope": slope})
    good = ok & np.isfinite(resid_sd)
    return (df[good].reset_index(drop=True), pg[good], pp[good])


def compute_features(atac, ga_norm, parts, A, pg, pp, gene_names, peak_names, cells_used):
    """7 base features per census row (pg, pp index into the donor's pair arrays)."""
    rng = np.random.default_rng(SEED)
    feats = {k: np.zeros(len(pg), dtype=np.float64) for k in
             ["acc_sparsity", "ga_sd", "focal_share_raw", "CAI",
              "n_window_peaks", "gene_len", "acc_tot"]}
    gt_sorted_idx = np.argsort(gene_names)
    # window peaks per gene: first reduced-range window (sorted gene regions)
    gt = pd.read_csv(GENE_TSV, sep="\t")
    first_rng = gt.sort_values(["gene_name", "start"]).groupby("gene_name", sort=False).first()
    pk_start_sorted = {c: parts[parts["chr"] == c].sort_values("start")
                       for c in parts["chr"].unique()}
    parts_end = parts["end"].to_numpy()
    pk_col_all = pd.Series(np.arange(len(peak_names)), index=peak_names)

    atac_raw = atac.X.tocsc()          # CSC: fast repeated column slices
    atac_norm = log1p_cpm(atac_raw.tocsr()).tocsc()
    ga_d = ga_norm.toarray().astype(np.float32)

    # group census rows by gene for window ops
    order = np.argsort(pg, kind="stable")
    ub = np.unique(pg[order], return_index=True)
    genes_u, starts = ub[0], ub[1]
    for k in range(len(genes_u)):
        g_i = genes_u[k]
        lo_i, hi_i = starts[k], (starts[k + 1] if k + 1 < len(starts) else len(order))
        rows_g = order[lo_i:hi_i]
        gname = gene_names[g_i]
        row = first_rng.loc[gname]
        chrom_pk = pk_start_sorted[row["chr"]]
        ps, pe, pidx = (chrom_pk["start"].to_numpy(), chrom_pk["end"].to_numpy(),
                        chrom_pk.index.to_numpy())
        lo = max(np.searchsorted(pe, row["start"], side="right") - 1, 0)
        hi = np.searchsorted(ps, row["end"], side="left")
        w = pidx[lo:hi]
        w = w[parts_end[w] >= row["start"]]
        w = np.sort(w)
        feats["n_window_peaks"][rows_g] = len(w)
        feats["gene_len"][rows_g] = row["end"] - row["start"]
        if len(w):
            wr = np.asarray(atac_raw[:, w].sum(axis=1)).ravel()
        else:
            wr = np.zeros(atac_raw.shape[0])
        feats["acc_tot"][rows_g] = wr.mean()
        feats["ga_sd"][rows_g] = ga_d[:, g_i].std(ddof=1)
        if len(w) >= 2:
            sw = np.asarray(atac_norm[:, w].todense(), dtype=np.float32)
            sd = sw.std(axis=0, ddof=1)
            okp = sd > 0
            cai_v = 0.0
            if okp.sum() >= 2:
                z = (sw[:, okp] - sw[:, okp].mean(0)) / sd[okp]
                cc = (z.T @ z) / sw.shape[0]
                iu = np.triu_indices_from(cc, k=1)
                cai_v = float(np.abs(cc[iu]).mean())
        else:
            cai_v = 0.0
        feats["CAI"][rows_g] = cai_v
        pcols = pk_col_all.loc[peak_names[pp[rows_g]]].to_numpy()
        arm = np.asarray(atac_raw[:, pcols].todense(), dtype=np.float32)
        feats["acc_sparsity"][rows_g] = (arm == 0).mean(axis=0)
        feats["focal_share_raw"][rows_g] = (arm / np.maximum(wr[:, None], 1)).mean(axis=0)
    return pd.DataFrame(feats)


def main():
    t0 = time.time()
    os.makedirs(RES, exist_ok=True)
    gene_tsv = pd.read_csv(GENE_TSV, sep="\t")
    rng = np.random.default_rng(SEED)
    census_all, feat_all = [], []
    qc_summary = {}
    for donor, gsm in DONORS.items():
        gsmdir = os.path.join(DATA, gsm)
        print(f"[{donor} / {gsm}]", flush=True)
        rna, atac = load_donor(gsmdir, t0)
        cl = annotate(rna)
        qc_summary[donor] = dict(n_cells=int(rna.shape[0]), n_peaks=int(atac.shape[1]),
                                 cell_types={k: int(v) for k, v in
                                             pd.Series(np.asarray(cl)).value_counts().items()})
        A, gene_names, parts = build_ga(atac, gene_tsv)
        print(f"  incidence nnz={A.nnz} genes={len(gene_names)} peaks={len(parts)} "
              f"({time.time()-t0:.0f}s)", flush=True)
        ga_raw = (A @ atac.X.T).T.tocsr()
        ga_norm = log1p_cpm(ga_raw)
        atac_norm = log1p_cpm(atac.X)
        ce, pg, pp = census_fits(ga_norm, atac_norm, A, gene_names,
                                 atac.var_names.to_numpy(), rng)
        print(f"  census rows {len(ce)} ({time.time()-t0:.0f}s)", flush=True)
        pdf = compute_features(atac, ga_norm, parts, A, pg, pp, gene_names,
                               atac.var_names.to_numpy(), rna.shape[0])
        ce["donor"] = donor
        ce["cell_type"] = "ALL"
        census_all.append(ce)
        feat_all.append(pdf)
        # secondary grain: donor x cell type (major types with >= MIN_CELLS_GROUP cells)
        for ct in pd.Series(np.asarray(cl)).value_counts().index:
            if ct not in ("Beta", "Alpha", "Acinar", "Ductal"):
                continue
            mcells = np.where(np.asarray(cl) == ct)[0]
            if len(mcells) < MIN_CELLS_GROUP:
                continue
            sub_ga = log1p_cpm(ga_raw[mcells])
            sub_at = log1p_cpm(atac.X[mcells])
            ce2, _, _ = census_fits(sub_ga, sub_at, A, gene_names,
                                    atac.var_names.to_numpy(), rng,
                                    max_pairs=60_000)
            ce2["donor"] = donor
            ce2["cell_type"] = ct
            census_all.append(ce2)
        print(f"  donor done ({time.time()-t0:.0f}s)", flush=True)
        del rna, atac, ga_raw, ga_norm, atac_norm, A
    census = pd.concat(census_all, ignore_index=True)
    census["saturated"] = (census["resid_sd"] < NEAR_SAT_SD).astype(int)
    feats = pd.concat(feat_all, ignore_index=True)
    # features were computed only for the ALL (donor-grain) rows, in order
    assert len(feats) == len(census[census.cell_type == "ALL"]), "row mismatch"
    X = build_features(feats, FEAT_SETS["C_extended"])
    np.save(os.path.join(RES, "l5_features_C.npy"), X)
    feats.to_csv(os.path.join(RES, "l5_features.csv"), index=False)
    census.to_csv(os.path.join(RES, "l5_census.csv"), index=False)
    with open(os.path.join(RES, "l5_qc_summary.json"), "w") as f:
        json.dump(qc_summary, f, indent=1)
    print(f"DONE rows={len(census)} pos={int(census.saturated.sum())} "
          f"({time.time()-t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
