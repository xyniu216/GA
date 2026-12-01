"""L5: frozen-model prediction + evaluation on GSE273594 census rows.

Loads the frozen RF (C_extended) from v2_risk_model_search/results/final_model_v2.joblib
(NO retraining), predicts on L5 18-column features, reports:
  - AUC (DeLong CI) overall and per donor / disease group / cell type
  - calibration (Brier, intercept, slope)
  - predicted-score distribution vs the dataset's own saturation rate
Outputs: results/l5_external.csv, results/l5_calibration.csv
"""
import os
import sys
import joblib
import numpy as np
import pandas as pd

sys.path.insert(0, "/mnt/data/scATCA/02_scripts/v2_risk_model_search/code")
from common import auc_delong, calibration  # noqa: E402

BASE = "/mnt/data/scATCA/02_scripts/v2_risk_model_search/L5_external"
RES = os.path.join(BASE, "results")
MODEL = "/mnt/data/scATCA/02_scripts/v2_risk_model_search/results/final_model_v2.joblib"


def main():
    bundle = joblib.load(MODEL)
    model, feats = bundle["model"], bundle["feature_spec"]
    census = pd.read_csv(os.path.join(RES, "l5_census.csv"))
    X = np.load(os.path.join(RES, "l5_features_C.npy"))
    groups = pd.read_csv(os.path.join(RES, "donor_groups.csv"))
    gmap = groups.set_index("donor")["group"].to_dict()
    census = census[census.cell_type == "ALL"].reset_index(drop=True)
    assert len(census) == len(X)
    census["group"] = census["donor"].map(gmap)
    p = model.predict_proba(X)[:, 1]
    census["score"] = p
    y = census["saturated"].values

    rows = []
    def add(tag, mask):
        m = np.asarray(mask)
        if m.sum() == 0 or y[m].sum() == 0 or y[m].sum() == m.sum():
            auc = lo = hi = np.nan
        else:
            auc, lo, hi = auc_delong(p[m], y[m])
        brier, cal_i, cal_s = calibration(y[m], p[m])
        rows.append(dict(eval=tag, n=int(m.sum()), n_pos=int(y[m].sum()),
                         prevalence=float(y[m].mean()), auc=auc, lo=lo, hi=hi,
                         brier=brier, cal_intercept=cal_i, cal_slope=cal_s,
                         mean_score=float(p[m].mean())))
    add("ALL", np.ones(len(census), bool))
    for d in sorted(census.donor.unique()):
        add(f"donor:{d}", (census.donor == d).values)
    for g in sorted(census.group.unique()):
        add(f"group:{g}", (census.group == g).values)
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(RES, "l5_external.csv"), index=False)
    print(out.round(4).to_string(index=False))
    census.to_csv(os.path.join(RES, "l5_scored.csv"), index=False)

    # sanity: features match feature_spec order
    from common import build_features  # noqa
    ref = build_features(pd.read_csv(os.path.join(RES, "l5_features.csv")), feats)
    assert np.allclose(ref, X), "feature matrix does not match frozen spec"


if __name__ == "__main__":
    main()
