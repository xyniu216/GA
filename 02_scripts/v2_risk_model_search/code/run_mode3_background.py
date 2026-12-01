"""Mode 3 (control): original design — train on the 70-pair candidate set
(70 pairs x 4 conditions = 280 rows), externally validate on the genome-wide
background (all census rows of non-candidate pairs; donors fully overlapping
with training — this is the design shown to fail in the census README).
Labels: loose (resid_sd<0.05) primary + strict (+R2>0.9) sensitivity.
Records every attempt to mode3_background_grid.csv."""
import sys, time, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
from common import (Data, FEAT_SETS, MODELS, build_features, add_derived_columns,
                    auc_delong, calibration, SEED)

SETS = ["A_orig3", "B_plusCAI", "C_extended"]


def main():
    D = Data()
    df = add_derived_columns(D.census, D)
    df["saturated"] = (df["resid_sd"] < 0.05).astype(int)
    df["strict"] = ((df["resid_sd"] < 0.05) & (df["r2"] > 0.9)).astype(int)
    df["CAI"] = df["CAI"].fillna(0.0)
    is_cand = df["pair_id"].isin(D.cand70).values
    tr = df[is_cand].reset_index(drop=True)
    te = df[~is_cand].reset_index(drop=True)
    print(f"train {len(tr)} rows ({tr.saturated.sum()} sat); test {len(te)} rows "
          f"({te.saturated.sum()} sat, prevalence {te.saturated.mean():.3f})", flush=True)

    rows = []
    for lab in ["saturated", "strict"]:
        ytr, yte = tr[lab].values, te[lab].values
        for sname in SETS:
            feats = FEAT_SETS[sname]
            Xtr, Xte = build_features(tr, feats), build_features(te, feats)
            for mname, factory in MODELS.items():
                t0 = time.time()
                try:
                    fit_fn, needs_g = (factory() if mname in ("firth", "glmm_pql")
                                       else factory(mname))
                    if needs_g:
                        pred = fit_fn(Xtr, ytr, tr.pair_id.values)
                        p = pred(Xte, te.pair_id.values)
                    else:
                        pred = fit_fn(Xtr, ytr)
                        p = pred(Xte)
                    auc, lo, hi = auc_delong(p, yte)
                    brier, ci, cs = calibration(yte, p)
                    rows.append(dict(mode="background_70pair", label=lab, model=mname,
                                     feat_set=sname, auc=auc, lo=lo, hi=hi,
                                     brier=brier, cal_intercept=ci, cal_slope=cs,
                                     n_train=len(tr), n_test=len(te),
                                     n_pos_test=int(yte.sum()),
                                     secs=round(time.time() - t0, 1)))
                except Exception as e:
                    rows.append(dict(mode="background_70pair", label=lab, model=mname,
                                     feat_set=sname, auc=np.nan, error=str(e)[:200]))
                print(f"  {lab:9s} {mname:11s} {sname:11s} "
                      f"AUC={rows[-1].get('auc', np.nan):.3f} ({time.time()-t0:.0f}s)",
                      flush=True)
                pd.DataFrame(rows).to_csv(f"{os.path.dirname(os.path.abspath(__file__))}/../results/mode3_background_grid.csv",
                                          index=False)
    print("DONE")


if __name__ == "__main__":
    main()
