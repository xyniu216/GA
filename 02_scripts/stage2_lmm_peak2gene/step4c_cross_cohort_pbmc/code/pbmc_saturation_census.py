#!/usr/bin/env python
"""
step4c: Independent-cohort validation of GeneActivity (GA) near-saturation diagnosis
        on 10x PBMC 10k multiome (RNA + ATAC, single donor).

Replicates the main-cohort (human islet scATAC) census:
  pair universe = all (gene, peak-in-GA-window) pairs
  per pair x cell-cluster: OLS GA ~ accessibility (cell-level log1p(CPM))
  report residual SD, R^2, slope; near-saturation = resid_sd < 0.05

Plus unique to this dataset: per-gene Pearson correlation between GA and
true RNA expression across all cells (5,000 sampled expressed genes).
"""
import json
import logging
import os
import sys
import time

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
from scipy import stats

BASE = "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step4c_cross_cohort_pbmc"
H5 = "/mnt/data/scATCA/01_data/external_datasets/10x_pbmc_10k/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5"
GENE_TSV = os.path.join(BASE, "results/gencode_v19_hg38_gene_regions.tsv")
RES = os.path.join(BASE, "results")

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[logging.StreamHandler(sys.stdout),
              logging.FileHandler(os.path.join(BASE, "logs/pbmc_saturation_census.log"), mode="w")],
)
log = logging.getLogger(__name__)

RNG = np.random.default_rng(42)
MAX_PAIRS = 200_000
N_GENES_COR = 5_000
NEAR_SAT_SD = 0.05
STRICT_R2 = 0.9
MIN_CELLS = 300

MARKERS = {
    "T cell": ["CD3D", "CD3E"],
    "B cell": ["CD79A", "MS4A1"],
    "NK cell": ["NKG7", "GNLY"],
    "Monocyte": ["LYZ", "S100A8"],
}


def load_multiome():
    log.info("Loading multiome h5: %s", H5)
    with h5py.File(H5, "r") as f:
        def visit(name, obj):
            if isinstance(obj, h5py.Dataset):
                log.info("  dataset %s %s", name, obj.shape)
        f.visititems(visit)
    adata = sc.read_10x_h5(H5, gex_only=False)
    log.info("AnnData shape: %s", adata.shape)
    log.info("Feature types: %s", adata.var["feature_types"].value_counts().to_dict())
    rna = adata[:, adata.var["feature_types"] == "Gene Expression"].copy()
    atac = adata[:, adata.var["feature_types"] == "Peaks"].copy()
    log.info("RNA: %s genes x %s cells; ATAC: %s peaks x %s cells",
             rna.shape[0], rna.shape[1], atac.shape[0], atac.shape[1])
    # restrict to shared barcodes (should already be identical)
    shared = rna.obs_names.intersection(atac.obs_names)
    rna = rna[shared].copy()
    atac = atac[shared].copy()
    return rna, atac


def cluster_cells(rna):
    log.info("Clustering cells from RNA markers (score mean of marker sets)")
    rna.var_names_make_unique()
    upper = {g.upper() for g in rna.var_names}
    for ct, mks in MARKERS.items():
        present = [m for m in mks if m in upper]
        log.info("  %s markers present: %s", ct, present)
    scores = {}
    for ct, mks in MARKERS.items():
        idx = [np.where(rna.var_names.str.upper() == m)[0] for m in mks
               if (rna.var_names.str.upper() == m).any()]
        idx = np.concatenate(idx) if idx else np.array([], dtype=int)
        if len(idx) == 0:
            continue
        sub = rna.X[:, idx]
        sub = sub.toarray() if sp.issparse(sub) else sub
        scores[ct] = np.log1p(sub.mean(axis=1))
    scdf = pd.DataFrame(scores, index=rna.obs_names)
    maxct = scdf.idxmax(axis=1)
    maxsc = scdf.max(axis=1)
    # require the winning score > 0 (some signal) else Other
    labels = np.where(maxsc > 0, maxct, "Other")
    rna.obs["cluster"] = pd.Categorical(labels)
    counts = rna.obs["cluster"].value_counts()
    log.info("Cluster sizes:\n%s", counts)
    keep = counts[counts > MIN_CELLS].index.tolist()
    log.info("Clusters kept (> %d cells): %s", MIN_CELLS, keep)
    return keep, scdf


def build_ga(atac, gene_tsv):
    """GA raw counts = sum of counts of all peaks overlapping the gene window."""
    peak_names = atac.var_names.to_numpy()
    parts = pd.DataFrame([p.replace(":", "-").split("-") for p in peak_names],
                         columns=["chr", "start", "end"])
    parts["start"] = parts["start"].astype(int)
    parts["end"] = parts["end"].astype(int)
    log.info("Peaks parsed: %d", len(parts))

    gene_tsv = gene_tsv[gene_tsv["chr"].isin(parts["chr"].unique())]
    # interval overlap via two-pointer per chromosome
    gene_names = np.sort(gene_tsv["gene_name"].unique())
    gidx = {g: i for i, g in enumerate(gene_names)}
    n_genes = len(gene_names)
    n_peaks = len(parts)

    gi, pj = [], []
    for chrom in parts["chr"].unique():
        pk = parts[parts["chr"] == chrom].sort_values("start")
        gn = gene_tsv[gene_tsv["chr"] == chrom]
        if gn.empty:
            continue
        # sweep: for each gene interval, find overlapping peaks via searchsorted
        ps = pk["start"].to_numpy()
        pe = pk["end"].to_numpy()
        pidx = pk.index.to_numpy()
        for _, row in gn.iterrows():
            lo = np.searchsorted(pe, row["start"], side="right") - 1
            lo = max(lo, 0)
            hi = np.searchsorted(ps, row["end"], side="left")
            if hi <= lo:
                continue
            gi.extend([gidx[row["gene_name"]]] * (hi - lo))
            pj.extend(pidx[lo:hi].tolist())
    A = sp.csr_matrix((np.ones(len(gi), dtype=np.int8), (gi, pj)),
                      shape=(n_genes, n_peaks))
    log.info("Gene-peak incidence: %d genes x %d peaks, %d overlaps",
             n_genes, n_peaks, A.nnz)
    ga_raw = A @ atac.X.T  # genes x cells
    ga_raw = ga_raw.T.tocsr()  # cells x genes
    return ga_raw, A, gene_names


def log1p_cpm(mat, axis_lib=0):
    """mat: cells x features (sparse). Normalize each cell to CPM then log1p."""
    lib = np.asarray(mat.sum(axis=axis_lib)).ravel()
    lib[lib == 0] = 1.0
    scale = sp.diags(1e6 / lib)
    out = (mat * scale).tocsr()
    out.data = np.log1p(out.data)
    return out


def census_pairs(ga_norm, atac_norm, A, gene_names, peak_names, clusters, keep):
    n_pairs_total = A.nnz
    log.info("Pair universe: %d", n_pairs_total)
    A_coo = A.tocoo()
    if n_pairs_total > MAX_PAIRS:
        sel = RNG.choice(n_pairs_total, MAX_PAIRS, replace=False)
        sel.sort()
        pg = A_coo.row[sel]
        pp = A_coo.col[sel]
    else:
        pg, pp = A_coo.row, A_coo.col

    ga_d = ga_norm.toarray()  # cells x genes
    at_d = atac_norm          # cells x peaks (sparse)

    cluster_idx = {c: np.where(clusters == c)[0] for c in keep}
    records = []
    BLOCK = 5000
    for ct in keep:
        idx = cluster_idx[ct]
        sub_ga = ga_d[idx]           # n_c x n_genes
        sub_at = at_d[idx]           # n_c x n_peaks sparse
        n_c = len(idx)
        done = 0
        for s in range(0, len(pg), BLOCK):
            g_b = pg[s:s + BLOCK]
            p_b = pp[s:s + BLOCK]
            X = np.asarray(sub_at[:, p_b].todense())   # n_c x B
            Y = sub_ga[:, g_b]                          # n_c x B
            xbar = X.mean(axis=0); ybar = Y.mean(axis=0)
            xc = X - xbar; yc = Y - ybar
            sxx = (xc * xc).sum(axis=0)
            syy = (yc * yc).sum(axis=0)
            sxy = (xc * yc).sum(axis=0)
            ok = (sxx > 1e-10) & (syy > 1e-10)
            slope = np.where(ok, sxy / np.where(sxx > 0, sxx, 1), np.nan)
            r = np.where(ok, sxy / np.sqrt(np.where(sxx * syy > 0, sxx * syy, 1)), np.nan)
            resid = yc - xc * slope
            rsd = np.sqrt((resid * resid).sum(axis=0) / max(n_c - 2, 1))
            for k in np.where(ok)[0]:
                records.append((gene_names[g_b[k]], peak_names[p_b[k]], ct, n_c,
                                float(rsd[k]), float(r[k] ** 2), float(slope[k])))
            done += int(ok.sum())
        log.info("  cluster %s done: %d testable pair-fits", ct, done)
    df = pd.DataFrame(records, columns=["gene", "peak", "cluster", "n_cells",
                                        "resid_sd", "r2", "slope"])
    return df


def ga_rna_correlations(ga_norm, rna_norm, gene_names, rna_var_names):
    common = np.intersect1d(gene_names, rna_var_names)
    log.info("Common genes between GA windows and RNA: %d", len(common))
    # expressed genes: mean RNA > 0
    gset = common
    gi = np.array([np.where(gene_names == g)[0][0] for g in gset])
    ri = np.array([np.where(rna_var_names == g)[0][0] for g in gset])
    sub_rna = rna_norm[:, ri]
    mean_expr = np.asarray(sub_rna.mean(axis=0)).ravel()
    expressed = mean_expr > 0
    gset = gset[expressed]
    gi = gi[expressed]
    ri = ri[expressed]
    mean_expr = mean_expr[expressed]
    log.info("Expressed common genes: %d", len(gset))
    if len(gset) > N_GENES_COR:
        sel = RNG.choice(len(gset), N_GENES_COR, replace=False)
        gset, gi, ri, mean_expr = gset[sel], gi[sel], ri[sel], mean_expr[sel]
    ga_d = ga_norm.toarray()
    rna_d = rna_norm.toarray()
    cors, pvals = [], []
    for k in range(len(gset)):
        x = ga_d[:, gi[k]]
        y = rna_d[:, ri[k]]
        if x.std() < 1e-8 or y.std() < 1e-8:
            cors.append(np.nan); pvals.append(np.nan); continue
        r, p = stats.pearsonr(x, y)
        cors.append(float(r)); pvals.append(float(p))
    df = pd.DataFrame({"gene": gset, "pearson_r": cors, "p_value": pvals,
                       "mean_rna_cpm_log1p": mean_expr})
    return df


def summarize(census, cor_df, keep, n_pairs_total):
    def bimodality(vals):
        vals = vals[~np.isnan(vals)]
        if len(vals) < 100:
            return {"testable": int(len(vals)), "bimodal": None, "dip_p": None}
        try:
            from diptest import diptest
            dip, p = diptest(vals)
            return {"testable": int(len(vals)), "bimodal": bool(p < 0.05),
                    "dip_p": float(p), "dip_stat": float(dip)}
        except ImportError:
            # Hartigan dip fallback: compare 2-GMM vs 1-GMM BIC
            from sklearn.mixture import GaussianMixture
            v = vals.reshape(-1, 1)
            g1 = GaussianMixture(1).fit(v)
            g2 = GaussianMixture(2).fit(v)
            return {"testable": int(len(vals)),
                    "bimodal": bool(g2.bic(v) < g1.bic(v)),
                    "bic1": float(g1.bic(v)), "bic2": float(g2.bic(v))}

    out = {"pair_universe_total": int(n_pairs_total),
           "pairs_sampled": int(len(census)),
           "near_saturation_resid_sd_threshold": NEAR_SAT_SD,
           "strict_definition": {"r2_threshold": STRICT_R2},
           "clusters": {}}
    for ct in keep:
        sub = census[census["cluster"] == ct]
        testable = sub.dropna(subset=["resid_sd"])
        n = len(testable)
        near = (testable["resid_sd"] < NEAR_SAT_SD).mean() if n else np.nan
        strict = ((testable["resid_sd"] < NEAR_SAT_SD) & (testable["r2"] > STRICT_R2)).mean() if n else np.nan
        out["clusters"][ct] = {
            "n_cells": int(sub["n_cells"].iloc[0]) if n else 0,
            "n_pairs_testable": int(n),
            "near_saturation_rate": float(near),
            "strict_rate": float(strict),
            "resid_sd_quantiles": {q: float(testable["resid_sd"].quantile(q)) for q in [0.05, 0.25, 0.5, 0.75, 0.95]},
            "r2_median": float(testable["r2"].median()),
            "bimodality": bimodality(testable["resid_sd"].to_numpy()),
        }
    cr = cor_df["pearson_r"].dropna()
    out["ga_vs_rna"] = {
        "n_genes": int(len(cr)),
        "pearson_r_five_number": {"min": float(cr.min()), "q1": float(cr.quantile(.25)),
                                   "median": float(cr.median()), "q3": float(cr.quantile(.75)),
                                   "max": float(cr.max())},
        "mean": float(cr.mean()),
        "strong_abs_r_gt_0.5_fraction": float((cr.abs() > 0.5).mean()),
        "weak_abs_r_lt_0.3_fraction": float((cr.abs() < 0.3).mean()),
    }
    return out


def main():
    t0 = time.time()
    rna, atac = load_multiome()
    keep, _ = cluster_cells(rna)
    clusters = rna.obs["cluster"].to_numpy()

    gene_tsv = pd.read_csv(GENE_TSV, sep="\t")
    log.info("Gene regions: %d intervals", len(gene_tsv))

    ga_raw, A, gene_names = build_ga(atac, gene_tsv)
    ga_norm = log1p_cpm(ga_raw)
    atac_norm = log1p_cpm(atac.X)
    rna_norm = log1p_cpm(rna.X)
    log.info("Normalization done (log1p CPM, per-modality library size)")

    census = census_pairs(ga_norm, atac_norm, A, gene_names,
                          atac.var_names.to_numpy(), clusters, keep)
    census.to_csv(os.path.join(RES, "pbmc_saturation_census.csv"), index=False)
    log.info("Census written: %d rows", len(census))

    cor_df = ga_rna_correlations(ga_norm, rna_norm, gene_names, rna.var_names.to_numpy())
    cor_df.to_csv(os.path.join(RES, "pbmc_ga_vs_rna_correlations.csv"), index=False)

    summary = summarize(census, cor_df, keep, A.nnz)
    summary["runtime_seconds"] = round(time.time() - t0, 1)
    with open(os.path.join(RES, "pbmc_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    log.info("Summary:\n%s", json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
