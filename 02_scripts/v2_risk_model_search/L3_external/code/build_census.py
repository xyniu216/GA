"""Build GSE194401 (Weng 2023) donor-level census + features with the exact
training-pipeline conventions (v2_ga_rescue_census / common.py), then score
with the frozen final_model_v2.joblib.

Grain: donor-level primary (11 donors: HT1-7, T2D1-4; conditions HT / T2D),
plate-level sensitivity (46 plates). Peak universe = training consensus peaks
(406,890) so window geometry, n_window_peaks, gene_len match training exactly.

Outputs (results/):
  gse194401_donor_census.csv, gse194401_plate_census.csv,
  gse194401_external.csv (AUC/calibration), gse194401_feature_drift.csv,
  gse194401_summary.json, donor/plate sparse count matrices (.npz)
"""
import json, os, sys, time
sys.path.insert(0, "/mnt/data/scATCA/02_scripts/v2_risk_model_search/code")
import joblib
import numpy as np
import pandas as pd
import scipy.sparse as sp
from common import (build_features, auc_delong, calibration, FEAT_SETS, SEED)

BASE = "/mnt/data/scATCA/02_scripts/v2_risk_model_search/L3_external"
RES = f"{BASE}/results"
DATA = "/mnt/data/scATCA/02_scripts/v2_risk_model_search/results/data"
INTERVALS = ("/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/"
             "step4c_cross_cohort_pbmc/results/gencode_v19_hg38_gene_regions.tsv")
MODEL = ("/mnt/data/scATCA/02_scripts/v2_risk_model_search/results/"
         "final_model_v2.joblib")
THRESH = 0.05
DONORS_COND = lambda d: "HT" if d.startswith("HT") else "T2D"


# ----------------------------------------------------------------- load counts
def load_count_matrix(grain="donor"):
    """returns (counts sparse peaks x samples, sample names, sample->donor map)"""
    plates = sorted(f[:-4] for f in os.listdir(f"{RES}/counts") if f.endswith(".npz"))
    cols, names = [], []
    pmap = {}
    for p in plates:
        z = np.load(f"{RES}/counts/{p}.npz")
        n = int(z["n_peaks"][0])
        cols.append(sp.csr_matrix((z["cnt"].astype(np.float64),
                                   (z["idx"], np.zeros(len(z["idx"]), dtype=int))),
                                  shape=(n, 1)))
        names.append(p)
        pmap[p] = p.rsplit(".", 1)[0]
    M = sp.hstack(cols).tocsr()  # peaks x plates
    if grain == "plate":
        return M, names, pmap
    donors = sorted(set(pmap.values()))
    agg = np.zeros((M.shape[0], len(donors)))
    for j, p in enumerate(names):
        agg[:, donors.index(pmap[p])] += M[:, j].toarray().ravel()
    return sp.csr_matrix(agg), donors, {d: d for d in donors}


# ----------------------------------------------------------------- geometry
def load_geometry():
    pk = pd.read_csv(f"{DATA}/peaks_gr.tsv.gz", sep="\t")
    pairs = pd.read_csv(f"{DATA}/pairs.tsv", sep="\t")
    gw = pd.read_csv(f"{DATA}/gene_windows.tsv", sep="\t")  # first range incl +/-
    iv = pd.read_csv(INTERVALS, sep="\t")
    return pk, pairs, gw, iv


def chr_peak_arrays(pk):
    """per-chr arrays aligned in start-sorted order: (starts sorted, ends of
    those same peaks, original peak row indices). e is sorted consistently with
    s so positional slicing e[:n_le] is valid."""
    out = {}
    for chrom, sub in pk.groupby("chr"):
        s = sub["start"].to_numpy()
        e = sub["end"].to_numpy()
        gi = sub.index.to_numpy()
        o = np.argsort(s, kind="stable")
        out[str(chrom)] = (s[o], e[o], gi[o])
    return out


def overlap_idx(pa, iv_df):
    """peak indices overlapping each interval (findOverlaps equivalent)."""
    res = []
    for chrom, sub in iv_df.groupby("chr"):
        if chrom not in pa:
            continue
        s, e, gi = pa[chrom]
        for _, r in sub.iterrows():
            lo = np.searchsorted(s, r["end"], side="right")
            cand = gi[:lo]
            w = cand[e[cand] >= r["start"]]
            res.append((r.name, w))
    return res


def window_peak_lists(pk, gw):
    """per common.py window_peak_lists: containment pk_s<=end & pk_e>=start,
    cap 50 via numpy rng(SEED+i). Returns (lists, uncapped counts)."""
    pa = chr_peak_arrays(pk)
    lists, cnts = [], np.zeros(len(gw), dtype=np.int64)
    for i, r in enumerate(gw.itertuples()):
        s, e, gi = pa[str(r.chr)]          # sorted-by-start arrays, gi = orig idx
        n_le = np.searchsorted(s, r.end, side="right")
        pos = np.nonzero(e[:n_le] >= r.start)[0]
        w = gi[pos]
        cnts[i] = len(w)
        if len(w) > 50:
            w = np.random.default_rng(SEED + i).permutation(w)[:50]
        lists.append(np.sort(w))
    return lists, cnts


# ----------------------------------------------------------------- census math
def logcpm(x, lib):
    return np.log2((x + 0.5) / ((lib + 1) / 1e6))


def run_census(M, samples, sample_cond, pk, pairs, gw, lists, cnts, label):
    """M: peaks x samples (sparse csr). Returns census feature frame."""
    t0 = time.time()
    conds = ["HT", "T2D"]
    sample_cond = np.array([sample_cond(s) for s in samples])
    lib_pk = np.asarray(M.sum(axis=0)).ravel()
    norm = M.multiply(1.0 / lib_pk[None, :] * 1e4)
    norm = norm.tocsr()
    norm.data = np.log1p(norm.data)

    # --- GA raw counts: sum peaks over ALL intervals of each gene ---
    pa = chr_peak_arrays(pk)
    iv_names = pd.read_csv(INTERVALS, sep="\t")
    genes_all = np.sort(iv_names["gene_name"].unique())
    # sparse gene x peak incidence over all genes
    rows, cols = [], []
    iv_idx = iv_names.reset_index(drop=True)
    iv_idx["row"] = pd.factorize(iv_idx["gene_name"], sort=True)[0]
    for chrom, sub in iv_idx.groupby("chr"):
        if chrom not in pa:
            continue
        s, e, gi = pa[chrom]               # sorted-by-start, gi = orig peak idx
        for r in sub.itertuples():
            lo = np.searchsorted(s, r.end, side="right")
            pos = np.nonzero(e[:lo] >= r.start)[0]
            w = gi[pos]
            rows.append(np.full(len(w), r.row))
            cols.append(w)
    rows = np.concatenate(rows); cols = np.concatenate(cols)
    A = sp.csr_matrix((np.ones(len(rows)), (rows, cols)),
                      shape=(len(genes_all), M.shape[0]))
    ga_raw = (A @ M).toarray()          # all genes x samples
    lib_ga = ga_raw.sum(axis=0)
    ga = logcpm(ga_raw, lib_ga)
    g_map = pd.Series(np.arange(len(genes_all)), index=genes_all)

    # --- pair-level raw matrices ---
    # census peaks -> consensus peaks by coordinate overlap (findOverlaps,
    # 1:1 per census peak — same convention as 01_build_ga_donor_matrices.R)
    pp = pairs["peak"].str.rsplit("-", n=2, expand=True)
    pp.columns = ["chr", "start", "end"]
    pp["start"] = pp["start"].astype(np.int64)
    pp["end"] = pp["end"].astype(np.int64)
    pidx = np.full(len(pairs), -1, dtype=np.int64)
    for chrom, sub in pp.groupby("chr"):
        cons = pk[pk["chr"] == chrom].sort_values("start")
        cs = cons["start"].to_numpy(); ce = cons["end"].to_numpy()
        orig = cons.index.to_numpy()  # row index into pk (RangeIndex)
        idx_sub = sub.index.to_numpy()
        s = sub["start"].to_numpy(); e = sub["end"].to_numpy()
        lo = np.searchsorted(cs, e, side="right")
        for k in range(len(sub)):
            cand = np.arange(lo[k])
            w = cand[ce[cand] >= s[k]]
            assert len(w) == 1, f"pair peak {sub.index[k]} overlaps {len(w)} consensus peaks"
            pidx[idx_sub[k]] = orig[w[0]]
    assert (pidx >= 0).all()
    acc_raw = M[pidx, :].toarray()                     # pairs x samples
    acc = logcpm(acc_raw, lib_pk)

    # --- window raw counts per census gene (first reduced range) ---
    gpos = pd.Series(np.arange(len(gw)), index=gw["gene"].values)
    wr_rows, wr_cols = [], []
    for gi_g, w in enumerate(lists):
        wr_rows.append(np.full(len(w), gi_g))
        wr_cols.append(w)
    wr_rows = np.concatenate(wr_rows); wr_cols = np.concatenate(wr_cols)
    W = sp.csr_matrix((np.ones(len(wr_rows)), (wr_rows, wr_cols)),
                      shape=(len(gw), M.shape[0]))
    win_raw = (W @ M).toarray()
    gene_len = (gw["end"] - gw["start"]).values

    ga_idx = g_map.loc[pairs["gene"].values].values
    widx = gpos.loc[pairs["gene"].values].values

    rows_out = []
    for c in conds:
        ii = np.where(sample_cond == c)[0]
        n = len(ii)
        X = acc[:, ii]; Y = ga[ga_idx][:, ii]
        mx = X.mean(axis=1); my = Y.mean(axis=1)
        dx = X - mx[:, None]; dy = Y - my[:, None]
        sxx = (dx * dx).sum(axis=1); sst = (dy * dy).sum(axis=1)
        sxy = (dx * dy).sum(axis=1)
        ok = sxx > 1e-12
        slope = np.where(ok, sxy / np.where(sxx == 0, 1, sxx), np.nan)
        sse = np.where(ok, np.maximum(sst - slope * sxy, 0), np.nan)
        r2 = np.where(ok & (sst > 0), 1 - sse / np.where(sst == 0, 1, sst), np.nan)
        rsd = np.sqrt(sse / (n - 2))
        ar = acc_raw[:, ii]; wr = win_raw[widx][:, ii]
        df = pd.DataFrame(dict(
            pair_id=pairs["pair_id"], gene=pairs["gene"], peak=pairs["peak"],
            condition=c, n_sample=n, slope=slope, r2=r2, resid_sd=rsd,
            ga_sd=np.sqrt(sst / (n - 1)),
            acc_sparsity=(ar == 0).mean(axis=1),
            focal_share_raw=(ar / np.maximum(wr, 1)).mean(axis=1),
            acc_tot=wr.mean(axis=1),
            n_window_peaks=cnts[widx], gene_len=gene_len[widx],
            win_raw_mean=wr.mean(axis=1)))
        df["saturated"] = (df["resid_sd"] < THRESH).astype(float)
        df.loc[df["resid_sd"].isna(), "saturated"] = np.nan
        rows_out.append(df)
    cen = pd.concat(rows_out, ignore_index=True)
    print(f"  census {label}: {len(cen)} rows "
          f"({time.time()-t0:.0f}s)", flush=True)

    # --- CAI per census gene over ALL samples (training computes on all 41 donors) ---
    t0 = time.time()
    D = norm.toarray()  # peaks x samples (dense for corr speed)
    cai = np.full(len(gw), np.nan)
    for k in range(len(gw)):
        w = lists[k]
        if len(w) < 2:
            continue
        sw = D[w, :]
        sd = sw.std(axis=1, ddof=1)
        okp = sd > 0
        if okp.sum() < 2:
            continue
        sw = sw[okp]
        z = (sw - sw.mean(axis=1, keepdims=True)) / sw.std(axis=1, ddof=1)[:, None]
        cc = (z @ z.T) / sw.shape[1]
        iu = np.triu_indices_from(cc, k=1)
        cai[k] = np.abs(cc[iu]).mean()
    cen["CAI"] = cai[gpos.loc[cen["gene"].values].values]
    print(f"  CAI {label} done ({time.time()-t0:.0f}s)", flush=True)
    return cen


def main():
    t0 = time.time()
    pk, pairs, gw, iv = load_geometry()
    lists, cnts = window_peak_lists(pk, gw)

    for grain in ["donor", "plate"]:
        M, samples, pmap = load_count_matrix(grain)
        print(f"{grain}: peaks x samples = {M.shape}, lib totals "
              f"{np.asarray(M.sum(0)).ravel().astype(int).tolist()}", flush=True)
        cen = run_census(M, samples,
                         (lambda s: pmap[s][:2] if pmap[s].startswith("HT") else "T2D")
                         if grain == "plate" else DONORS_COND,
                         pk, pairs, gw, lists, cnts, grain)
        cen.to_csv(f"{RES}/gse194401_{grain}_census.csv", index=False)
        M = M.tocoo()
        np.savez_compressed(f"{RES}/gse194401_{grain}_peak_counts.npz",
                            row=M.row, col=M.col, data=M.data,
                            shape=np.array(M.shape),
                            samples=np.array(samples))

    # ---------------- frozen model scoring ----------------
    t0 = time.time()
    model = joblib.load(MODEL)
    feats = model["feature_spec"]
    assert feats == FEAT_SETS["C_extended"]
    rf = model["model"]

    don = pd.read_csv(f"{RES}/gse194401_donor_census.csv")
    pla = pd.read_csv(f"{RES}/gse194401_plate_census.csv")

    # training reference (identical recipe to run_pbmc_external.py; cached by
    # code/cache_islet_ref.py — 127,205 rows, 47,205 positives, matches joblib)
    Xiso_ref = np.load(f"{RES}/islet_ref_features_C.npy")
    ref = pd.read_csv(f"{RES}/islet_ref_subsample.csv")

    out_rows = []
    for grain, cen in [("donor", don), ("plate", pla)]:
        cen = cen.copy()
        cen["CAI"] = cen["CAI"].fillna(0.0)
        ok = cen["resid_sd"].notna()
        X = build_features(cen, feats)
        p = rf.predict_proba(X)[:, 1]
        cen["pred"] = p
        yv = cen["saturated"].values
        for tag, m in [("ALL", np.ones(len(cen), bool)),
                       ("HT", (cen["condition"] == "HT").values),
                       ("T2D", (cen["condition"] == "T2D").values)]:
            m = m & ok
            auc, lo, hi = auc_delong(p[m], yv[m])
            brier, icept, slope_ = calibration(yv[m], p[m])
            out_rows.append(dict(grain=grain, eval="raw_scale", subset=tag,
                                 n=int(m.sum()),
                                 n_pos=int(yv[m].sum()),
                                 prevalence=float(np.nanmean(yv[m])),
                                 auc=auc, lo=lo, hi=hi,
                                 brier=brier, cal_intercept=icept,
                                 cal_slope=slope_))
        # quantile-mapped sensitivity into islet training distribution
        # (same per-column empirical mapping as run_pbmc_external.py)
        Xq = X.copy().astype(float)
        for j in range(Xq.shape[1]):
            src = Xq[:, j]
            qr = Xiso_ref[:, j]
            qs = np.quantile(src, np.linspace(0, 1, 101))
            qrr = np.quantile(qr, np.linspace(0, 1, 101))
            Xq[:, j] = np.interp(src, qs, qrr)
        pq = rf.predict_proba(Xq)[:, 1]
        for tag, m in [("ALL", np.ones(len(cen), bool)),
                       ("HT", (cen["condition"] == "HT").values),
                       ("T2D", (cen["condition"] == "T2D").values)]:
            m = m & ok
            auc, lo, hi = auc_delong(pq[m], yv[m])
            out_rows.append(dict(grain=grain, eval="quantile_mapped", subset=tag,
                                 n=int(m.sum()), n_pos=int(yv[m].sum()),
                                 prevalence=float(np.nanmean(yv[m])),
                                 auc=auc, lo=lo, hi=hi,
                                 brier=np.nan, cal_intercept=np.nan,
                                 cal_slope=np.nan))
        cen.to_csv(f"{RES}/gse194401_{grain}_census_scored.csv", index=False)
        np.save(f"{RES}/gse194401_{grain}_features_C.npy", X)

    ext = pd.DataFrame(out_rows)
    ext.to_csv(f"{RES}/gse194401_external.csv", index=False)
    print(ext.round(3).to_string(index=False), flush=True)

    # ---------------- feature drift ----------------
    # islet side: FULL census frame (same pair universe, all 4 conditions) so
    # row weighting matches the GSE194401 frame; GSE194401 CAI := 0 as in
    # model scoring; NaN-safe quantiles throughout.
    names = ["acc_sparsity", "ga_sd", "focal_share_raw", "CAI",
             "n_window_peaks", "gene_len", "acc_tot"]
    ref = pd.read_csv(f"{RES}/islet_full_features.csv")
    drift = []
    for j, nm in enumerate(names):
        row = dict(feature=nm,
                   islet_median=float(np.nanmedian(ref[nm])),
                   islet_p05=float(np.nanquantile(ref[nm], .05)),
                   islet_p95=float(np.nanquantile(ref[nm], .95)))
        for c in ["HT", "T2D"]:
            v = don.loc[don["condition"] == c, nm].astype(float).fillna(0.0)
            row[f"gse194401_{c}_median"] = float(np.median(v))
            row[f"gse194401_{c}_p05"] = float(np.quantile(v, .05))
            row[f"gse194401_{c}_p95"] = float(np.quantile(v, .95))
        drift.append(row)
    pd.DataFrame(drift).to_csv(f"{RES}/gse194401_feature_drift.csv", index=False)

    summary = dict(
        n_donors=11, n_plates=46,
        donors_HT=7, donors_T2D=4,
        label="resid_sd < 0.05 in per-condition OLS GA ~ accessibility "
              "(log2 CPM prior 0.5; donor-level grain)",
        auc_donor_all=float(ext.query("grain=='donor' and eval=='raw_scale' and subset=='ALL'")["auc"].iloc[0]),
    )
    with open(f"{RES}/gse194401_summary.json", "w") as f:
        json.dump(summary, f, indent=1)
    print(f"ALL DONE ({time.time()-t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
