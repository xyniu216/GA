"""Cache islet training reference (identical recipe to run_pbmc_external.py):
seed-100 subsample + FULL census feature frame for drift tables, plus training
single-peak-window label stats for context."""
import sys
sys.path.insert(0, "/mnt/data/scATCA/02_scripts/v2_risk_model_search/code")
import numpy as np, pandas as pd, joblib
from common import Data, add_derived_columns, build_features
D = Data()
iso = add_derived_columns(D.census, D)
iso["saturated"] = (iso["resid_sd"] < 0.05).astype(int)
iso["CAI"] = iso["CAI"].fillna(0.0)
cond = pd.Categorical(iso["condition"], categories=["ND_F","ND_M","T2D_F","T2D_M"]).codes
rng = np.random.default_rng(100)
y = iso["saturated"].values
idx_pos = np.where(y == 1)[0]; idx_neg = np.where(y == 0)[0]
neg_by = [idx_neg[cond[idx_neg] == c] for c in range(4)]
neg_sel = np.concatenate([rng.choice(a, min(20000, len(a)), replace=False) for a in neg_by])
itr = np.concatenate([idx_pos, neg_sel]); rng.shuffle(itr)
model = joblib.load("/mnt/data/scATCA/02_scripts/v2_risk_model_search/results/final_model_v2.joblib")
X = build_features(iso, model["feature_spec"])
np.save("results/islet_ref_features_C.npy", X[itr])
iso.iloc[itr].to_csv("results/islet_ref_subsample.csv", index=False)
# full frame (pair universe matched to GSE194401 census rows), needed cols only
keep = ["condition", "acc_sparsity", "ga_sd", "focal_share_raw", "CAI",
        "n_window_peaks", "gene_len", "acc_tot", "resid_sd", "saturated", "n_window"]
iso[keep].to_csv("results/islet_full_features.csv", index=False)
np.save("results/islet_full_features_C.npy", X)
# training label context: single-peak windows (step4b n_window annotation)
ok = iso["resid_sd"].notna()
sp = ok & (iso["n_window"] == 1)
print("TRAIN_CONTEXT prevalence all:", round(float(iso.loc[ok,'saturated'].mean()),4),
      "| single-peak:", round(float(iso.loc[sp,'saturated'].mean()),4),
      "| multi-peak:", round(float(iso.loc[ok & ~sp,'saturated'].mean()),4))
print("TRAIN_CONTEXT median resid_sd single-peak:", round(float(iso.loc[sp,'resid_sd'].median()),4),
      "| multi-peak:", round(float(iso.loc[ok & ~sp,'resid_sd'].median()),4))
print("cached:", X[itr].shape, "positives:", int(y[itr].sum()), "| full:", X.shape)
