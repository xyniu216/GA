"""Mode 2 (primary): genome-wide LOCO — train on 3 conditions, externally
validate on the held-out condition (donors naturally disjoint across conditions).
Train set per fold: all positives + downsampled negatives (~100k rows).
Records every attempt to mode2_loco_grid.csv."""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from common import (Data, COND_ORDER, FEAT_SETS, MODELS, build_features,
                    add_derived_columns, auc_delong, calibration)

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")

N_NEG_PER_COND = 20000
SETS = ["A_orig3", "B_plusCAI", "C_extended"]
# firth/glmm are small-n estimators: run on A/B only (documented in README)
SMALLN_ONLY = {"firth", "glmm_pql"}


def main():
    D = Data()
    df = add_derived_columns(D.census, D)
    df["saturated"] = (df["resid_sd"] < 0.05).astype(int)
    n_na_cai = df["CAI"].isna().sum()
    df["CAI"] = df["CAI"].fillna(0.0)  # window<2 peaks -> 0, n_window_peaks in set C marks these
    assert df[["acc_sparsity", "ga_sd", "focal_share_raw"]].notna().all().all()
    print(f"rows: {len(df)}  positives: {df.saturated.sum()}  CAI-NA filled: {n_na_cai}",
          flush=True)

    cond = pd.Categorical(df["condition"], categories=COND_ORDER).codes
    rows = []
    for ho in range(4):
        tr = cond != ho
        te = ~tr
        # training sample: all positives + N_NEG_PER_COND negatives per train condition
        rng = np.random.default_rng(100 + ho)
        idx_pos = np.where(tr & (df.saturated.values == 1))[0]
        idx_neg = np.where(tr & (df.saturated.values == 0))[0]
        neg_by_cond = [idx_neg[cond[idx_neg] == c] for c in range(4) if c != ho]
        neg_sel = np.concatenate([rng.choice(a, min(N_NEG_PER_COND, len(a)), replace=False)
                                  for a in neg_by_cond])
        itr = np.concatenate([idx_pos, neg_sel])
        rng.shuffle(itr)
        ytr = df.saturated.values[itr]
        print(f"\n=== held-out {COND_ORDER[ho]}: train n={len(itr)} "
              f"(pos={ytr.sum()}) test n={te.sum()} (pos={df.saturated.values[te].sum()}) ===",
              flush=True)

        for sname in SETS:
            Xall = build_features(df, FEAT_SETS[sname])
            Xtr, Xte = Xall[itr], Xall[te]
            yte = df.saturated.values[te]
            for mname, factory in MODELS.items():
                if mname in SMALLN_ONLY and sname == "C_extended":
                    continue
                for balanced in ([False, True] if mname in
                                 ("ridge", "rf", "gbm") else [False]):
                    t0 = time.time()
                    try:
                        fit_fn, needs_g = factory(mname, balanced) if mname not in (
                            "firth", "glmm_pql") else factory()
                        if needs_g:
                            pred = fit_fn(Xtr, ytr, df.pair_id.values[itr])
                            p = pred(Xte, df.pair_id.values[te])
                        else:
                            pred = fit_fn(Xtr, ytr)
                            p = pred(Xte)
                        auc, lo, hi = auc_delong(p, yte)
                        bg_mask = ~np.isin(df.pair_id.values[te], D.cand70)
                        auc_bg, lo_b, hi_b = auc_delong(p[bg_mask], yte[bg_mask])
                        brier, ci, cs = calibration(yte, p)
                        rows.append(dict(mode="loco", held_out=COND_ORDER[ho],
                                         model=mname, feat_set=sname,
                                         balanced=int(balanced), auc=auc, lo=lo, hi=hi,
                                         auc_bg=auc_bg, lo_bg=lo_b, hi_bg=hi_b,
                                         brier=brier, cal_intercept=ci, cal_slope=cs,
                                         n_train=len(itr), n_test=int(te.sum()),
                                         n_pos_test=int(yte.sum()),
                                         secs=round(time.time() - t0, 1)))
                    except Exception as e:
                        rows.append(dict(mode="loco", held_out=COND_ORDER[ho],
                                         model=mname, feat_set=sname,
                                         balanced=int(balanced), auc=np.nan,
                                         error=str(e)[:200]))
                    print(f"  {mname:11s} {sname:11s} bal={int(balanced)} "
                          f"AUC={rows[-1].get('auc', np.nan):.3f} "
                          f"({time.time()-t0:.0f}s)", flush=True)
                    pd.DataFrame(rows).to_csv(f"{RES}/mode2_loco_grid.csv", index=False)
    print("DONE")


if __name__ == "__main__":
    main()
