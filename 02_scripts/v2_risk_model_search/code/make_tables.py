"""Paper tables:
- table_master_summary.csv: best config per family x 3 validation modes (+ PBMC for RF).
- table_full_attempts.csv: every recorded attempt (all modes, all configs) with
  AUC, DeLong CI, Brier, calibration intercept/slope.
- table_ablation_feature_sets.csv: feature-set ablation (LOCO focus) with members.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")

FEAT_SET_MEMBERS = {
    "A_orig3": "acc_sparsity, ga_sd, focal_share_raw",
    "B_plusCAI": "A + CAI (mean |r| among window peaks, cap 50, seed 42)",
    "C_extended": ("B + n_window_peaks, gene_len (window span), acc_tot (window raw "
                   "count mean), 6 pairwise interactions, 3 squares, log1p(CAI), "
                   "log1p(ga_sd)"),
}


def main():
    loco = pd.read_csv(f"{RES}/mode2_loco_grid.csv").dropna(subset=["auc"])
    m1 = pd.read_csv(f"{RES}/mode1_donorcv_grid.csv").dropna(subset=["auc"])
    m3 = pd.read_csv(f"{RES}/mode3_background_grid.csv")
    m3s = m3[(m3.label == "saturated") & m3.auc.notna()].copy()

    # ---- full attempts table ----
    loco2 = loco.copy(); loco2["mode"] = "LOCO_genomewide"; loco2["label"] = "saturated"
    m12 = m1.copy(); m12["mode"] = "donor_disjoint_CV"; m12["label"] = "saturated"
    m32 = m3s.copy(); m32["mode"] = "bg70_original_design"
    cols = ["mode", "label", "model", "feat_set", "balanced", "auc", "lo",
            "hi", "brier", "cal_intercept", "cal_slope", "n_train",
            "n_test", "n_pos_test"]
    full = pd.concat([d.reindex(columns=cols) for d in (loco2, m12, m32)],
                     ignore_index=True)
    full["balanced"] = full["balanced"].fillna(0).astype(int)
    full.to_csv(f"{RES}/table_full_attempts.csv", index=False)

    # ---- master summary: best config per family ----
    def best(d, cols):
        g = d.groupby(["model"] + cols, as_index=False).agg(a=("auc", "mean"),
                                                            mn=("auc", "min"))
        return g.loc[g.groupby("model")["a"].idxmax()].set_index("model")

    lb = best(loco, ["feat_set", "balanced"])
    d1 = best(m1, ["feat_set"])
    b3 = best(m3s, ["feat_set"])
    rows = []
    for mo in lb.index:
        fs, bal = lb.loc[mo, "feat_set"], int(lb.loc[mo, "balanced"])
        bl = loco[(loco.model == mo) & (loco.feat_set == fs) & (loco.balanced == bal)]
        m1b = m1[(m1.model == mo) & (m1.feat_set == fs)]
        m3b = m3s[(m3s.model == mo) & (m3s.feat_set == fs)]
        per = {r.held_out: round(r.auc, 3) for r in bl.itertuples()}
        rows.append(dict(
            model=mo, feat_set=fs, balanced=bal,
            loco_ND_F=per.get("ND_F"), loco_ND_M=per.get("ND_M"),
            loco_T2D_F=per.get("T2D_F"), loco_T2D_M=per.get("T2D_M"),
            loco_mean_auc=round(bl.auc.mean(), 3), loco_min_auc=round(bl.auc.min(), 3),
            loco_mean_brier=round(bl.brier.mean(), 3),
            loco_mean_cal_slope=round(bl.cal_slope.mean(), 3),
            donor_cv_mean_auc=round(m1b.auc.mean(), 3) if len(m1b) else np.nan,
            donor_cv_min_auc=round(m1b.auc.min(), 3) if len(m1b) else np.nan,
            bg70_auc=round(m3b.auc.mean(), 3) if len(m3b) else np.nan,
            bg70_lo=round(m3b.lo.mean(), 3) if len(m3b) else np.nan,
            bg70_hi=round(m3b.hi.mean(), 3) if len(m3b) else np.nan,
            bg70_brier=round(m3b.brier.mean(), 3) if len(m3b) else np.nan))
    master = pd.DataFrame(rows).sort_values("loco_mean_auc", ascending=False)
    master.to_csv(f"{RES}/table_master_summary.csv", index=False)

    # ---- ablation ----
    L = loco.groupby(["model", "feat_set"], as_index=False).agg(
        mean_auc=("auc", "mean"), min_auc=("auc", "min"),
        mean_brier=("brier", "mean"), mean_cal_slope=("cal_slope", "mean"))
    ab = L.copy()
    ab["members"] = ab.feat_set.map(FEAT_SET_MEMBERS)
    ab = ab.sort_values(["model", "feat_set"])
    ab.to_csv(f"{RES}/table_ablation_feature_sets.csv", index=False)

    pd.set_option("display.width", 300)
    print("=== master ==="); print(master.round(3).to_string(index=False))
    print("\n=== ablation ==="); print(ab.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
