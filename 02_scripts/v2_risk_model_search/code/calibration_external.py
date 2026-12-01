#!/usr/bin/env python3
# Calibration assessment + L3 recalibration demo for the frozen v2 RF risk model.
# Inputs: per-row scored external validations (L3 GSE194401 donor grain; L5 nPOD T1D).
# Outputs: calibration_external.csv, calibration_bins.csv, l3_recalibration_demo.csv
import numpy as np, pandas as pd, os

BASE = "/mnt/f/云服务器/scATCA/02_scripts/v2_risk_model_search"
OUT = os.path.join(BASE, "results")

def logit(p):
    p = np.clip(p, 1e-9, 1 - 1e-9)
    return np.log(p / (1 - p))

def cal_intercept(y, lp):
    # intercept a with slope fixed at 1: sum(y) = sum(plogis(lp + a)); bisection
    lo, hi = -30.0, 30.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if (1 / (1 + np.exp(-(lp + mid)))).sum() < y.sum(): lo = mid
        else: hi = mid
    return 0.5 * (lo + hi)

def cal_slope_intercept(y, lp, iters=200):
    # 2-param Newton for logistic regression y ~ lp
    a, b = 0.0, 1.0
    X = np.column_stack([np.ones_like(lp), lp])
    for _ in range(iters):
        eta = X @ np.array([a, b])
        p = 1 / (1 + np.exp(-eta))
        W = p * (1 - p)
        g = X.T @ (y - p)
        H = (X * W[:, None]).T @ X
        try:
            step = np.linalg.solve(H, g)
        except np.linalg.LinAlgError:
            break
        a -= step[0]; b -= step[1]
        if max(abs(step)) < 1e-8: break
    return a, b

def brier(y, p): return float(np.mean((y - p) ** 2))

def bins_table(y, p, name, nbins=10):
    q = pd.qcut(pd.Series(p), nbins, duplicates="drop")
    t = pd.DataFrame({"bin": q.astype(str), "pred": p, "obs": y}).groupby("bin", observed=True).agg(
        n=("obs", "size"), mean_pred=("pred", "mean"), obs_rate=("obs", "mean"))
    t.insert(0, "dataset", name)
    return t.reset_index()

rows, bins = [], []
specs = {
    "L3_GSE194401_donor": (os.path.join(BASE, "L3_external/results/gse194401_donor_census_scored.csv"), "pred", "saturated"),
    "L5_nPOD_T1D":        (os.path.join(BASE, "L5_external/results/l5_scored.csv"), "score", "saturated"),
}
for name, (path, pcol, ycol) in specs.items():
    df = pd.read_csv(path)
    df = df.dropna(subset=[pcol, ycol])
    p = df[pcol].to_numpy(float); y = df[ycol].to_numpy(float)
    lp = logit(p)
    ci = cal_intercept(y, lp)
    a2, b2 = cal_slope_intercept(y, lp)
    rows.append(dict(dataset=name, n=len(y), n_pos=int(y.sum()), prevalence=y.mean(),
                     mean_score=p.mean(), brier=brier(y, p),
                     cal_intercept=ci, cal_slope=b2, cal_int_free=a2))
    bins.append(bins_table(y, p, name))
    print(name, "n=", len(y), "prev=", round(y.mean(), 4), "brier=", round(brier(y, p), 4),
          "cal_int=", round(ci, 3), "cal_slope=", round(b2, 3))

pd.DataFrame(rows).to_csv(os.path.join(OUT, "calibration_external.csv"), index=False)
pd.concat(bins).to_csv(os.path.join(OUT, "calibration_bins.csv"), index=False)

# ---- L3 recalibration demo: intercept correction to observed prevalence ----
df = pd.read_csv(specs["L3_GSE194401_donor"][0]).dropna(subset=["pred", "saturated"])
p = df["pred"].to_numpy(float); y = df["saturated"].to_numpy(float)
lp = logit(p)
delta = cal_intercept(y, lp)          # intercept that matches mean prediction to prevalence
p_rec = 1 / (1 + np.exp(-(lp + delta)))
demo = pd.DataFrame([
    dict(stage="before_recalibration", brier=brier(y, p),    mean_pred=p.mean(),    prevalence=y.mean(), cal_intercept=delta,  note="raw frozen-model scores"),
    dict(stage="after_intercept_only", brier=brier(y, p_rec), mean_pred=p_rec.mean(), prevalence=y.mean(), cal_intercept=0.0,    note="logit(p)+delta; delta solved to match L3 prevalence"),
])
demo.to_csv(os.path.join(OUT, "l3_recalibration_demo.csv"), index=False)
print("L3 recalibration: brier", round(brier(y, p), 4), "->", round(brier(y, p_rec), 4),
      "; delta =", round(delta, 4), "; mean_pred", round(p.mean(), 4), "->", round(p_rec.mean(), 4),
      "vs prevalence", round(y.mean(), 4))
print("DONE")
