"""Mode 1: within-condition donor-disjoint CV.
For each condition (T2D_F excluded: only 4 donors, cannot form two disjoint
subsets each >=3 donors), donors are partitioned into folds of ~3. For each
fold: features (ga_sd, acc_sparsity, focal_share_raw) and the label (resid_sd,
r2) are RECOMPUTED on the train donors / test donors respectively, so test
donors never enter training. CAI is recomputed per donor subset (window-peak
correlation), mirroring the census convention. All fits vectorized.
Pair subset: N_PAIRS per condition (all condition-saturated pairs included).
Records every attempt to mode1_donorcv_grid.csv."""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from common import (Data, COND_ORDER, FEAT_SETS, MODELS, build_features, CORE3,
                    auc_delong, calibration, SEED)

N_PAIRS = 30000
FOLDS = {"ND_F": 3, "ND_M": 5, "T2D_M": 3}   # fold count; groups of ~3 donors
SETS = ["A_orig3", "B_plusCAI"]
MODEL_SUBSET = ["ridge", "lasso", "rf", "gbm", "mlp", "gam", "firth", "glmm_pql"]


def ols_block(X, Y):
    """per-row OLS Y~X. returns slope, r2, resid_sd (df=n-2), acc_sd, ga_sd.
    X: P x n (accessibility logCPM), Y: P x n (GA logCPM)."""
    mx = X.mean(axis=1, keepdims=True)
    my = Y.mean(axis=1, keepdims=True)
    dx = X - mx
    dy = Y - my
    sxx = (dx * dx).sum(axis=1)
    sst = (dy * dy).sum(axis=1)
    sxy = (dx * dy).sum(axis=1)
    ok = sxx > 1e-12
    n = X.shape[1]
    slope = np.where(ok, sxy / np.where(ok, sxx, 1), np.nan)
    sse = np.where(ok, np.maximum(sst - slope * sxy, 0), np.nan)
    r2 = np.where(ok & (sst > 0), 1 - sse / np.where(sst > 0, sst, 1), np.nan)
    rsd = np.sqrt(sse / (n - 2))
    acc_sd = np.sqrt(sxx / (n - 1))
    ga_sd = np.sqrt(sst / (n - 1))
    return slope, r2, rsd, acc_sd, ga_sd


def subset_frame(D, pair_rows, cond_donors, test_donors, train_donors):
    """Build a feature/label frame for `pair_rows` (rows into pairs table) using
    the given donor index vectors. test frame uses test_donors, train uses
    train_donors."""
    genes = D.pairs["gene"].values[pair_rows]
    g_map = pd.Series(np.arange(len(D.ga_names)), index=D.ga_names)
    w_map = pd.Series(np.arange(len(D.win_names)), index=D.win_names)
    gi = g_map.loc[genes].values
    wi = w_map.loc[genes].values
    acc = D.mat("acc")[pair_rows][:, cond_donors]          # P x n_cond
    ga = D.mat("ga")[gi][:, cond_donors]
    ar = D.mat("acc_raw")[pair_rows][:, cond_donors]
    wr = D.mat("win_raw")[wi][:, cond_donors]

    def make(drel, want_cai=True):
        X = acc[:, drel]
        Y = ga[:, drel]
        slope, r2, rsd, acc_sd, ga_sd = ols_block(X, Y)
        ars = ar[:, drel]
        wrs = wr[:, drel]
        fs = ars / np.maximum(wrs, 1)
        cai = D.cai(wi, np.asarray(cond_donors)[drel]) if want_cai else np.nan
        return pd.DataFrame(dict(
            pair_id=D.pairs["pair_id"].values[pair_rows],
            gene=genes, slope=slope, r2=r2, resid_sd=rsd,
            acc_sd=acc_sd, ga_sd=ga_sd,
            acc_sparsity=(ars == 0).mean(axis=1),
            focal_share_raw=fs.mean(axis=1), CAI=cai))

    return make(np.array(train_donors)), make(np.array(test_donors))


def main():
    D = Data()
    dm = D.donor_meta
    ga_mat = D.mat("ga")
    acc_mat = D.mat("acc")
    rows = []
    rng = np.random.default_rng(SEED)

    for cname, k in FOLDS.items():
        cd = np.where(dm["condition"].values == cname)[0]
        n = len(cd)
        # full-condition fit once per condition (CAI not needed, computed anyway once)
        full = subset_frame(D, np.arange(len(D.pairs)), cd, np.arange(n), np.arange(n))[0]
        sat_rows = np.where(full.resid_sd.values < 0.05)[0]
        other = np.setdiff1d(np.arange(len(D.pairs)), sat_rows)
        perm = rng.permutation(n)
        # fold sizes as even as possible, each >=3 donors (needed for resid_sd)
        bounds = np.linspace(0, n, k + 1).round().astype(int)
        for f in range(k):
            td = perm[bounds[f]:bounds[f + 1]]
            rd = np.setdiff1d(np.arange(n), td)
            if len(td) < 3:
                print(f"skip {cname} fold {f}: test n={len(td)} < 3")
                continue
            take_other = rng.choice(other, min(N_PAIRS - len(sat_rows), len(other)),
                                    replace=False)
            prows = np.concatenate([sat_rows, take_other])
            tr_df, te_df = subset_frame(D, prows, cd, td, rd)
            for d in (tr_df, te_df):
                d["saturated"] = (d.resid_sd < 0.05).astype(int)
                d["CAI"] = d["CAI"].fillna(0.0)
            keep = np.isfinite(tr_df.resid_sd.values) & np.isfinite(te_df.resid_sd.values)
            tr_df, te_df = tr_df[keep].reset_index(drop=True), te_df[keep].reset_index(drop=True)
            for sname in SETS:
                feats = FEAT_SETS[sname]
                Xtr = build_features(tr_df, feats)
                Xte = build_features(te_df, feats)
                ytr, yte = tr_df.saturated.values, te_df.saturated.values
                for mname in MODEL_SUBSET:
                    factory = MODELS[mname]
                    t0 = time.time()
                    try:
                        fit_fn, needs_g = (factory() if mname in ("firth", "glmm_pql")
                                           else factory(mname))
                        if needs_g:
                            pred = fit_fn(Xtr, ytr, tr_df.pair_id.values)
                            p = pred(Xte, te_df.pair_id.values)
                        else:
                            pred = fit_fn(Xtr, ytr)
                            p = pred(Xte)
                        auc, lo, hi = auc_delong(p, yte)
                        brier, ci, cs = calibration(yte, p)
                        rows.append(dict(mode="donor_cv", condition=cname, fold=f,
                                         n_test_donors=len(td), model=mname,
                                         feat_set=sname, auc=auc, lo=lo, hi=hi,
                                         brier=brier, cal_intercept=ci, cal_slope=cs,
                                         n_train=len(tr_df), n_test=len(te_df),
                                         n_pos_test=int(yte.sum()),
                                         secs=round(time.time() - t0, 1)))
                    except Exception as e:
                        rows.append(dict(mode="donor_cv", condition=cname, fold=f,
                                         model=mname, feat_set=sname, auc=np.nan,
                                         error=str(e)[:200]))
                    print(f"  {cname} f{f} {mname:9s} {sname} "
                          f"AUC={rows[-1].get('auc', np.nan):.3f} ({time.time()-t0:.0f}s)",
                          flush=True)
                    pd.DataFrame(rows).to_csv(f"{os.path.dirname(os.path.abspath(__file__))}/../results/mode1_donorcv_grid.csv",
                                              index=False)
    print("DONE")


if __name__ == "__main__":
    main()
