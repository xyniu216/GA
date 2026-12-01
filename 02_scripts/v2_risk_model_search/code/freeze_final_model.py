"""Freeze the final v2 risk model: RF + C_extended, deterministic recipe.
Training set = ALL positive rows (resid_sd<0.05) + 20k negatives per condition,
seed 100 (mirrors train_sample convention of run_final.py)."""
import sys, os, json, joblib
import numpy as np
import pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import Data, FEAT_SETS, build_features, add_derived_columns, SEED, COND_ORDER
from sklearn.ensemble import RandomForestClassifier

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
N_NEG_PER_COND = 20000

D = Data()
df = add_derived_columns(D.census, D)
df["saturated"] = (df["resid_sd"] < 0.05).astype(int)
df["CAI"] = df["CAI"].fillna(0.0)

feats = FEAT_SETS["C_extended"]
Xall = build_features(df, feats)
y = df["saturated"].values
cond = pd.Categorical(df["condition"], categories=COND_ORDER).codes

rng = np.random.default_rng(100)
idx_pos = np.where(y == 1)[0]
neg_sel = np.concatenate([
    rng.choice(np.where((y == 0) & (cond == c))[0],
               min(N_NEG_PER_COND, int(((y == 0) & (cond == c)).sum())),
               replace=False)
    for c in range(4)])
itr = np.concatenate([idx_pos, neg_sel])
rng.shuffle(itr)
print("train rows:", len(itr), "pos:", int(y[itr].sum()))

model = RandomForestClassifier(n_estimators=300, n_jobs=10, random_state=SEED,
                               min_samples_leaf=5)
model.fit(Xall[itr], y[itr])

out = os.path.join(RES, "final_model_v2.joblib")
joblib.dump({"model": model, "feature_spec": feats, "seed": int(SEED),
             "train_rows": int(len(itr)), "train_pos": int(y[itr].sum()),
             "sklearn_version": __import__("sklearn").__version__}, out)
print("saved:", out)
print("apparent train AUC check:",
      __import__("sklearn.metrics", fromlist=["roc_auc_score"]).roc_auc_score(
          y[itr], model.predict_proba(Xall[itr])[:, 1]).round(4))
