"""Cross-dataset external validation: islet-trained RF (C_extended) -> 10x PBMC 10k.

Features for PBMC rows are computed from the raw PBMC matrices with the same
definitions as common.py (adapted to cell-level grain, mirroring step4c):
  acc_sparsity  = fraction of cluster cells with zero raw focal-peak count
  ga_sd         = SD (ddof=1) of GA log1p(CPM) within cluster cells
  focal_share_raw = mean over cells of acc_raw / max(win_raw, 1); win_raw = sum of
                  raw counts over the gene's FIRST reduced-range window peaks
  acc_tot       = cluster mean of win_raw
  n_window_peaks/gene_len = window (first reduced range, already +/-2kb in TSV)
  CAI           = mean |r| among window peaks (cap 50, per-gene seed 42) on
                  log1p(CPM) ATAC values across cluster cells
Grain/normalization difference vs islet training data (donor-level logCPM, prior 0.5)
is intrinsic and discussed in the README; a per-feature empirical-quantile mapping
sensitivity is included.
Outputs: results/pbmc_external.csv, results/pbmc_feature_drift.csv
"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import h5py
import scanpy as sc
import scipy.sparse as sp

from common import (Data, COND_ORDER, FEAT_SETS, MODELS, build_features,
                    add_derived_columns, auc_delong, calibration, SEED)

H5 = "/mnt/data/scATCA/01_data/external_datasets/10x_pbmc_10k/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5"
GENE_TSV = "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step4c_cross_cohort_pbmc/results/gencode_v19_hg38_gene_regions.tsv"
CENSUS_CSV = "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step4c_cross_cohort_pbmc/results/pbmc_saturation_census.csv"
RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
MARKERS = {"T cell": ["CD3D", "CD3E"], "B cell": ["CD79A", "MS4A1"],
           "NK cell": ["NKG7", "GNLY"], "Monocyte": ["LYZ", "S100A8"]}


def log1p_cpm(mat):
    # NOTE: replicates step4c's log1p_cpm exactly (column scaling by feature
    # totals x1e6) so feature scales match the PBMC census fits.
    lib = np.asarray(mat.sum(axis=0)).ravel()
    lib[lib == 0] = 1.0
    out = (mat * sp.diags(1e6 / lib)).tocsr()
    out.data = np.log1p(out.data)
    return out


def main():
    t0 = time.time()
    adata = sc.read_10x_h5(H5, gex_only=False)
    rna = adata[:, adata.var["feature_types"] == "Gene Expression"].copy()
    atac = adata[:, adata.var["feature_types"] == "Peaks"].copy()
    shared = rna.obs_names.intersection(atac.obs_names)
    rna, atac = rna[shared].copy(), atac[shared].copy()
    print(f"RNA {rna.shape}, ATAC {atac.shape} ({time.time()-t0:.0f}s)", flush=True)

    # --- clusters (identical to step4c) ---
    rna.var_names_make_unique()
    scores = {}
    for ct, mks in MARKERS.items():
        idx = [np.where(rna.var_names.str.upper() == m)[0] for m in mks
               if (rna.var_names.str.upper() == m).any()]
        idx = np.concatenate(idx) if idx else np.array([], dtype=int)
        sub = rna.X[:, idx]
        sub = sub.toarray() if sp.issparse(sub) else sub
        scores[ct] = np.log1p(sub.mean(axis=1))
    scdf = pd.DataFrame(scores, index=rna.obs_names)
    maxct, maxsc = scdf.idxmax(axis=1), scdf.max(axis=1)
    rna.obs["cluster"] = pd.Categorical(np.where(maxsc > 0, maxct, "Other"))
    print(rna.obs["cluster"].value_counts().to_dict(), flush=True)

    # --- GA incidence (identical to step4c build_ga) ---
    gt = pd.read_csv(GENE_TSV, sep="\t")
    peak_names = atac.var_names.to_numpy()
    parts = pd.DataFrame([p.replace(":", "-").split("-") for p in peak_names],
                         columns=["chr", "start", "end"])
    parts["start"] = parts["start"].astype(int)
    parts["end"] = parts["end"].astype(int)
    gt = gt[gt["chr"].isin(parts["chr"].unique())]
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
    print(f"incidence {A.shape} nnz={A.nnz} ({time.time()-t0:.0f}s)", flush=True)

    ga_raw = (A @ atac.X.T).T.tocsr()
    ga_norm = log1p_cpm(ga_raw)
    atac_norm = log1p_cpm(atac.X)
    print(f"normalized ({time.time()-t0:.0f}s)", flush=True)

    # --- census rows -> feature table ---
    ce = pd.read_csv(CENSUS_CSV)
    ce = ce.dropna(subset=["resid_sd"]).reset_index(drop=True)
    ce["saturated"] = (ce["resid_sd"] < 0.05).astype(int)
    clusters_kept = sorted(ce["cluster"].unique())
    cell_idx = {c: np.where(rna.obs["cluster"].to_numpy() == c)[0] for c in clusters_kept}

    # per-gene: first reduced range window peaks (sorted intervals), gene_len
    gt_sorted = gt.sort_values(["gene_name", "start"])
    first_rng = gt_sorted.groupby("gene_name", sort=False).first()
    pk_start_sorted = {chrom: parts[parts["chr"] == chrom].sort_values("start")
                       for chrom in parts["chr"].unique()}
    uniq_genes = ce["gene"].unique()
    gene_pos = {g: i for i, g in enumerate(uniq_genes)}
    n_peaks_window = {}
    window_peaks = {}
    gene_len = {}
    for g in uniq_genes:
        row = first_rng.loc[g]
        chrom_pk = pk_start_sorted[row["chr"]]
        ps, pe, pidx = chrom_pk["start"].to_numpy(), chrom_pk["end"].to_numpy(), chrom_pk.index.to_numpy()
        lo = max(np.searchsorted(pe, row["start"], side="right") - 1, 0)
        hi = np.searchsorted(ps, row["end"], side="left")
        w = pidx[lo:hi]
        w = w[parts["end"].to_numpy()[w] >= row["start"]]
        window_peaks[gene_pos[g]] = np.sort(w)
        n_peaks_window[gene_pos[g]] = len(w)
        gene_len[gene_pos[g]] = row["end"] - row["start"]
    print(f"windows for {len(uniq_genes)} genes ({time.time()-t0:.0f}s)", flush=True)

    # reduced GA matrix (census genes only) as dense
    gcols_all = pd.Series(np.arange(len(gene_names)), index=gene_names)
    gsel = gcols_all.loc[uniq_genes].values
    ga_norm_d = ga_norm[:, gsel].toarray()          # cells x uniq_genes
    atac_raw = atac.X
    pk_col_all = pd.Series(np.arange(len(peak_names)), index=peak_names)
    pk_col = pk_col_all.loc[ce["peak"].unique()].to_dict()

    feats = {k: np.zeros(len(ce)) for k in
             ["acc_sparsity", "ga_sd", "focal_share_raw", "CAI", "n_window_peaks",
              "gene_len", "acc_tot"]}
    parts_end = parts["end"].to_numpy()
    for c in clusters_kept:
        sel = np.where(ce["cluster"].to_numpy() == c)[0]
        cells = cell_idx[c]
        sub_raw = atac_raw[cells, :].tocsc()   # CSC: fast repeated column slices
        sub_norm = atac_norm[cells, :].tocsc()
        genes_c = ce["gene"].to_numpy()[sel]
        order = np.argsort(genes_c, kind="stable")
        sel_g = sel[order]
        genes_g = genes_c[order]
        ub = np.unique(genes_g, return_index=True)[1]
        for ubi in range(len(ub)):
            lo_i, hi_i = ub[ubi], (ub[ubi + 1] if ubi + 1 < len(ub) else len(genes_g))
            g = genes_g[lo_i]
            gp = gene_pos[g]
            rows_g = sel_g[lo_i:hi_i]
            w = window_peaks[gp]
            wr = np.asarray(sub_raw[:, w].sum(axis=1)).ravel()  # win_raw per cell
            if len(w) >= 2:
                sw = np.asarray(sub_norm[:, w].todense())
                sd = sw.std(axis=0, ddof=1)
                okp = sd > 0
                if okp.sum() >= 2:
                    z = (sw[:, okp] - sw[:, okp].mean(0)) / sd[okp]
                    cc = (z.T @ z) / len(cells)
                    iu = np.triu_indices_from(cc, k=1)
                    cai_v = np.abs(cc[iu]).mean()
                else:
                    cai_v = 0.0
            else:
                cai_v = 0.0
            ga_sd_v = ga_norm_d[cells, gp].std(ddof=1)
            # vectorized focal-peak ops for all rows of this gene
            pcols = [pk_col[ce["peak"].iloc[r]] for r in rows_g]
            arm = np.asarray(sub_raw[:, pcols].todense())   # n_c x n_rows
            feats["acc_sparsity"][rows_g] = (arm == 0).mean(axis=0)
            feats["focal_share_raw"][rows_g] = (arm / np.maximum(wr[:, None], 1)).mean(axis=0)
            feats["acc_tot"][rows_g] = wr.mean()
            feats["CAI"][rows_g] = cai_v
            feats["ga_sd"][rows_g] = ga_sd_v
            feats["n_window_peaks"][rows_g] = n_peaks_window[gp]
            feats["gene_len"][rows_g] = gene_len[gp]
        print(f"cluster {c} features done ({time.time()-t0:.0f}s)", flush=True)

    pdf = pd.DataFrame(feats)
    pdf["CAI"] = pdf["CAI"].fillna(0.0)
    Xpbmc = build_features(pdf, FEAT_SETS["C_extended"])
    np.save(f"{RES}/pbmc_features_C.npy", Xpbmc)
    pdf.to_csv(f"{RES}/pbmc_features.csv", index=False)
    ce.to_csv(f"{RES}/pbmc_census_merged.csv", index=False)
    print(f"features saved; positives {ce.saturated.mean():.3f} ({time.time()-t0:.0f}s)", flush=True)

    # --- train islet model on ALL conditions (same recipe as LOCO folds) ---
    D = Data()
    iso = add_derived_columns(D.census, D)
    iso["saturated"] = (iso["resid_sd"] < 0.05).astype(int)
    iso["CAI"] = iso["CAI"].fillna(0.0)
    cond = pd.Categorical(iso["condition"], categories=COND_ORDER).codes
    rng = np.random.default_rng(100)
    y = iso["saturated"].values
    idx_pos = np.where(y == 1)[0]
    idx_neg = np.where(y == 0)[0]
    neg_by = [idx_neg[cond[idx_neg] == c] for c in range(4)]
    neg_sel = np.concatenate([rng.choice(a, min(20000, len(a)), replace=False) for a in neg_by])
    itr = np.concatenate([idx_pos, neg_sel]); rng.shuffle(itr)
    Xiso = build_features(iso, FEAT_SETS["C_extended"])
    fit_fn, _ = MODELS["rf"]("rf", False)
    pred = fit_fn(Xiso[itr], y[itr])
    print(f"islet model trained on {len(itr)} rows ({time.time()-t0:.0f}s)", flush=True)

    p_raw = pred(Xpbmc)
    rows = []
    def add(tag, score, mask=None):
        m = np.ones(len(ce), bool) if mask is None else mask
        auc, lo, hi = auc_delong(score[m], ce["saturated"].values[m])
        rows.append(dict(eval=tag, cluster="ALL" if mask is None else str(ce["cluster"].unique()[0]) if False else "",
                         n=int(m.sum()), n_pos=int(ce["saturated"].values[m].sum()),
                         auc=auc, lo=lo, hi=hi,
                         prevalence=ce["saturated"].values[m].mean()))
    add("raw_scale", p_raw)
    for c in clusters_kept:
        add(f"raw_scale:{c}", p_raw, (ce["cluster"].to_numpy() == c))

    # per-feature empirical quantile mapping into islet training distribution
    Xq = Xpbmc.copy().astype(float)
    for j in range(Xq.shape[1]):
        src = Xq[:, j]
        ref = Xiso[itr][:, j]
        qs = np.quantile(src, np.linspace(0, 1, 101))
        qr = np.quantile(ref, np.linspace(0, 1, 101))
        Xq[:, j] = np.interp(src, qs, qr)
    p_qm = pred(Xq)
    add("quantile_mapped", p_qm)
    for c in clusters_kept:
        add(f"quantile_mapped:{c}", p_qm, (ce["cluster"].to_numpy() == c))
    out = pd.DataFrame(rows)
    cl = ce["cluster"].to_numpy()
    for i, r in out.iterrows():
        if ":" in r["eval"]:
            tag, c = r["eval"].split(":", 1)
            m = cl == c
            out.loc[i, "cluster"] = c
            out.loc[i, "eval"] = tag
    out.to_csv(f"{RES}/pbmc_external.csv", index=False)
    print(out.round(3).to_string(index=False), flush=True)

    # feature drift table: islet train quantiles vs PBMC quantiles (raw features)
    drift = []
    names = ["acc_sparsity", "ga_sd", "focal_share_raw", "CAI", "n_window_peaks",
             "gene_len", "acc_tot"]
    ref = iso.iloc[itr]
    for j, nm in enumerate(names):
        drift.append(dict(feature=nm,
                          islet_median=float(np.median(ref[nm])),
                          islet_p05=float(np.quantile(ref[nm], .05)),
                          islet_p95=float(np.quantile(ref[nm], .95)),
                          pbmc_median=float(np.median(pdf[nm])),
                          pbmc_p05=float(np.quantile(pdf[nm], .05)),
                          pbmc_p95=float(np.quantile(pdf[nm], .95))))
    pd.DataFrame(drift).to_csv(f"{RES}/pbmc_feature_drift.csv", index=False)
    print("DONE", time.time() - t0, flush=True)


if __name__ == "__main__":
    main()
