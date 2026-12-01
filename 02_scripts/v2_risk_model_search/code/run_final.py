"""Final stage: (a) pick best config by mean LOCO AUC from mode2 grid;
(b) stacking (rf+gbm+mlp -> ridge meta, inner 5-fold OOF);
(c) label sensitivities (strict, within-condition standardized z-label) for the
best family; (d) per-condition (unpooled) training sensitivity;
(e) bootstrap optimism for the selected config;
(f) permutation feature importance on held-out conditions.
Writes final_model_results.csv, final_sensitivities.csv, final_importance.csv."""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from common import (Data, COND_ORDER, FEAT_SETS, MODELS, build_features,
                    add_derived_columns, auc_delong, calibration, SEED, CORE3)

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
N_NEG_PER_COND = 20000


def load():
    D = Data()
    df = add_derived_columns(D.census, D)
    df["saturated"] = (df["resid_sd"] < 0.05).astype(int)
    df["strict"] = ((df["resid_sd"] < 0.05) & (df["r2"] > 0.9)).astype(int)
    df["CAI"] = df["CAI"].fillna(0.0)
    # within-condition standardized label: top decile of -resid_sd per condition
    df["z_top10"] = 0
    for c in COND_ORDER:
        m = df.condition == c
        thr = df.loc[m, "resid_sd"].quantile(0.1)
        df.loc[m, "z_top10"] = (df.loc[m, "resid_sd"] <= thr).astype(int)
    return D, df


def train_sample(df, ho, label="saturated", seed=100):
    cond = pd.Categorical(df["condition"], categories=COND_ORDER).codes
    tr = cond != ho
    rng = np.random.default_rng(seed + ho)
    y = df[label].values
    idx_pos = np.where(tr & (y == 1))[0]
    idx_neg = np.where(tr & (y == 0))[0]
    neg_by = [idx_neg[cond[idx_neg] == c] for c in range(4) if c != ho]
    neg_sel = np.concatenate([rng.choice(a, min(N_NEG_PER_COND, len(a)), replace=False)
                              for a in neg_by])
    itr = np.concatenate([idx_pos, neg_sel])
    rng.shuffle(itr)
    cond_tr = cond != ho
    te = np.where(~cond_tr)[0]
    return itr, te


def clip_logit(p):
    p = np.clip(np.asarray(p, float), 1e-6, 1 - 1e-6)
    return np.log(p / (1 - p))


def stack_fit_predict(Xtr, ytr, Xte, base_specs, n_inner=5, seed=SEED):
    """base_specs: list of (fit_fn). Returns stacked test predictions.
    Meta trained on inner-CV out-of-fold logit predictions."""
    n = len(ytr)
    rng = np.random.default_rng(seed)
    fold = rng.integers(0, n_inner, n)
    oof = np.zeros((n, len(base_specs)))
    for j, fn in enumerate(base_specs):
        for f in range(n_inner):
            m_tr, m_va = fold != f, fold == f
            pred = fn(Xtr[m_tr], ytr[m_tr])
            oof[m_va, j] = clip_logit(pred(Xtr[m_va]))
    from sklearn.linear_model import LogisticRegression
    meta = LogisticRegression(penalty="l2", C=1.0, max_iter=2000)
    meta.fit(oof, ytr)
    cols = []
    for fn in base_specs:
        pred = fn(Xtr, ytr)
        cols.append(clip_logit(pred(Xte)))
    return meta.predict_proba(np.column_stack(cols))[:, 1], meta


def main():
    grid = pd.read_csv(f"{RES}/mode2_loco_grid.csv")
    grid = grid.dropna(subset=["auc"])
    best = (grid.groupby(["model", "feat_set", "balanced"], as_index=False)
            .agg(mean_auc=("auc", "mean"), min_auc=("auc", "min"), mean_bg=("auc_bg", "mean"))
            .sort_values("mean_auc", ascending=False))
    print("=== LOCO grid ranking (top 12) ===")
    print(best.head(12).to_string(index=False))
    best_row = best.iloc[0]
    print("\nselected:", best_row.to_dict(), flush=True)

    D, df = load()
    mname, sname, bal = best_row.model, best_row.feat_set, int(best_row.balanced)
    feats = FEAT_SETS[sname]
    Xall = build_features(df, feats)
    y = df["saturated"].values

    rows, imp_rows = [], []
    # selected config: full LOCO detail + bootstrap optimism + importance
    for ho in range(4):
        itr, te = train_sample(df, ho)
        fit_fn, needs_g = MODELS[mname](mname, bool(bal)) if mname not in ("firth", "glmm_pql") \
            else MODELS[mname]()
        t0 = time.time()
        if needs_g:
            pred = fit_fn(Xall[itr], y[itr], df.pair_id.values[itr])
            p = pred(Xall[te], df.pair_id.values[te])
        else:
            pred = fit_fn(Xall[itr], y[itr])
            p = pred(Xall[te])
        auc, lo, hi = auc_delong(p, y[te])
        brier, ci, cs = calibration(y[te], p)
        rows.append(dict(stage="selected_loco", held_out=COND_ORDER[ho], model=mname,
                         feat_set=sname, balanced=bal, auc=auc, lo=lo, hi=hi,
                         brier=brier, cal_intercept=ci, cal_slope=cs,
                         secs=round(time.time() - t0, 1)))
        # permutation importance on this held-out condition
        rng = np.random.default_rng(SEED + ho)
        base = auc
        for j, fname in enumerate(feats):
            drops = []
            for rep in range(3):
                Xp = Xall[te].copy()
                Xp[:, j] = rng.permutation(Xp[:, j])
                if needs_g:
                    pp = pred(Xp, df.pair_id.values[te])
                else:
                    pp = pred(Xp)
                drops.append(base - auc_delong(pp, y[te])[0])
            imp_rows.append(dict(held_out=COND_ORDER[ho], feature=fname,
                                 importance=np.mean(drops)))
        print(f"selected {COND_ORDER[ho]} AUC={auc:.3f}", flush=True)

    # bootstrap optimism (selected config, pooled 3-condition training)
    ho = 3  # representative held-out condition (T2D_M)
    itr, te = train_sample(df, ho)
    Xtr, ytr = Xall[itr], y[itr]
    fit0, _ = (MODELS[mname](mname, bool(bal)) if mname not in ("firth", "glmm_pql")
               else MODELS[mname]())
    pred_full = fit0(Xtr, ytr)
    apparent = auc_delong(pred_full(Xtr), ytr)[0]
    opt = []
    rng = np.random.default_rng(7)
    for b in range(30):
        bi = rng.integers(0, len(ytr), len(ytr))
        try:
            pb = fit0(Xtr[bi], ytr[bi])
            opt.append(auc_delong(pb(Xtr[bi]), ytr[bi])[0] -
                       auc_delong(pb(Xtr), ytr)[0])
        except Exception:
            pass
    optimism = float(np.mean(opt))
    rows.append(dict(stage="bootstrap_optimism", model=mname, feat_set=sname,
                     balanced=bal, apparent_train_auc=apparent,
                     optimism=optimism,
                     optimism_corrected_auc=apparent - optimism))
    print(f"apparent={apparent:.3f} optimism={optimism:.3f}", flush=True)

    # ---- stacking (declared strategy): rf + gbm + mlp -> ridge meta ----
    base_fns = [MODELS["rf"]("rf", True)[0], MODELS["gbm"]("gbm", False)[0],
                MODELS["mlp"]("mlp")[0]]
    for ho in range(4):
        itr, te = train_sample(df, ho)
        Xtr, Xte = Xall[itr], Xall[te]
        ytr = y[itr]
        # stacking on feature set of the selected model; also on B for reference
        for tag, feats2 in [("selset", feats), ("B", FEAT_SETS["B_plusCAI"])]:
            X2 = build_features(df, feats2)
            t0 = time.time()
            p, meta = stack_fit_predict(X2[itr], ytr, X2[te], base_fns)
            auc, lo, hi = auc_delong(p, y[te])
            rows.append(dict(stage="stacking", held_out=COND_ORDER[ho],
                             feat_set=tag + ":" + sname if tag == "selset" else "B_plusCAI",
                             model="stack_rfgbm+mlp_ridge", auc=auc, lo=lo, hi=hi,
                             secs=round(time.time() - t0, 1)))
            print(f"stack {tag} {COND_ORDER[ho]} AUC={auc:.3f}", flush=True)

    # ---- label sensitivities for selected family (feat set B as canonical) ----
    Xb = build_features(df, FEAT_SETS["B_plusCAI"])
    for lab in ["strict", "z_top10"]:
        ylab = df[lab].values
        for ho in range(4):
            itr, te = train_sample(df, ho, label=lab)
            fit_fn, needs_g = MODELS[mname](mname, bool(bal))
            pred = fit_fn(Xb[itr], ylab[itr]) if not needs_g else \
                fit_fn(Xb[itr], ylab[itr], df.pair_id.values[itr])
            p = pred(Xb[te]) if not needs_g else pred(Xb[te], df.pair_id.values[te])
            rows.append(dict(stage="label_sensitivity", label=lab,
                             held_out=COND_ORDER[ho], model=mname,
                             feat_set="B_plusCAI", auc=auc_delong(p, ylab[te])[0]))
    # firth on strict label (small positives)
    for ho in range(4):
        itr, te = train_sample(df, ho, label="strict")
        ylab = df["strict"].values
        fit_fn, _ = MODELS["firth"]()
        pred = fit_fn(Xb[itr], ylab[itr])
        rows.append(dict(stage="label_sensitivity", label="strict_firth",
                         held_out=COND_ORDER[ho], model="firth",
                         feat_set="B_plusCAI", auc=auc_delong(pred(Xb[te]), ylab[te])[0]))

    # ---- unpooled training sensitivity: single-condition train -> other conditions ----
    cond = pd.Categorical(df["condition"], categories=COND_ORDER).codes
    for c_tr in range(4):
        rng = np.random.default_rng(300 + c_tr)
        m_tr_all = cond == c_tr
        idx_pos = np.where(m_tr_all & (y == 1))[0]
        idx_neg = np.where(m_tr_all & (y == 0))[0]
        sel = np.concatenate([idx_pos,
                              rng.choice(idx_neg, min(40000, len(idx_neg)), replace=False)])
        for c_te in range(4):
            if c_te == c_tr:
                continue
            m_te = np.where(cond == c_te)[0]
            fit_fn, needs_g = MODELS[mname](mname, bool(bal))
            if needs_g:
                pred = fit_fn(Xall[sel], y[sel], df.pair_id.values[sel])
                p = pred(Xall[m_te], df.pair_id.values[m_te])
            else:
                pred = fit_fn(Xall[sel], y[sel])
                p = pred(Xall[m_te])
            rows.append(dict(stage="unpooled", train_cond=COND_ORDER[c_tr],
                             held_out=COND_ORDER[c_te], model=mname, feat_set=sname,
                             auc=auc_delong(p, y[m_te])[0]))

    out = pd.DataFrame(rows)
    out.to_csv(f"{RES}/final_model_results.csv", index=False)
    pd.DataFrame(imp_rows).to_csv(f"{RES}/final_importance.csv", index=False)
    print("DONE")


if __name__ == "__main__":
    main()
