"""L3 external validation figures (GSE194401, frozen RF C_extended).

Fig 1: predicted near-saturation risk distributions — training reference (islet
census subsample), PBMC external, GSE194401 HT / T2D (donor grain), by label.
Fig 2: feature-drift panel — 7 base features, islet training quantile band vs
GSE194401 HT/T2D distributions.

Macron palette, Times serif, PDF + 300 dpi PNG.
"""
import sys
sys.path.insert(0, "/mnt/data/scATCA/02_scripts/v2_risk_model_search/code")
import joblib
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import rcParams

from common import build_features, FEAT_SETS, SEED

BASE = "/mnt/data/scATCA/02_scripts/v2_risk_model_search/L3_external"
V2 = "/mnt/data/scATCA/02_scripts/v2_risk_model_search"
MODEL = f"{V2}/results/final_model_v2.joblib"
MACRON = {"purple": "#AF7AA1", "pink": "#E7A5C9", "blue": "#76B7B2",
          "yellow": "#EDC948", "orange": "#F28E2B"}
rcParams.update({"font.family": "serif", "font.serif": ["Times", "Times New Roman"],
                 "font.size": 9, "axes.linewidth": 0.7,
                 "figure.dpi": 110})


def rain(ax, data, colors, labels, title, ylab="predicted risk P(saturated)"):
    """half-violin + jittered points, horizontal layout."""
    from scipy.stats import gaussian_kde
    xs = []
    for k, d in enumerate(data):
        d = np.asarray(d, float)
        d = d[np.isfinite(d)]
        pos = k + 1
        if len(d) > 10:
            kde = gaussian_kde(d)
            grid = np.linspace(d.min(), d.max(), 120)
            dens = kde(grid)
            dens = dens / dens.max() * 0.32
            ax.fill_betweenx(grid, pos, pos + dens, color=colors[k],
                             alpha=0.75, lw=0)
            ax.fill_betweenx(grid, pos - dens, pos, color=colors[k],
                             alpha=0.45, lw=0)
        rng = np.random.default_rng(SEED + k)
        jit = rng.uniform(-0.09, 0.09, len(d))
        ax.scatter(pos + jit, d, s=1.5, color="0.25", alpha=0.25, lw=0, zorder=3)
        ax.axhline(np.median(d), xmin=0, xmax=0, lw=0)  # noop keep axis
        ax.plot([pos - 0.3, pos + 0.3], [np.median(d)] * 2, color="black",
                lw=1.1, zorder=4)
        xs.append(pos)
    ax.set_xticks(xs)
    ax.set_xticklabels(labels, fontsize=8)
    ax.set_ylabel(ylab)
    ax.set_title(title)
    ax.set_xlim(0.4, len(data) + 0.6)


def main():
    model = joblib.load(MODEL)
    feats = model["feature_spec"]
    rf = model["model"]

    # training reference subsample (cached by code/cache_islet_ref.py; same
    # recipe as run_pbmc_external.py: seed-100 subsample of the islet census)
    p_iso = rf.predict_proba(np.load(f"{BASE}/results/islet_ref_features_C.npy"))[:, 1]

    # PBMC external (re-score from saved features)
    Xpbmc = np.load(f"{V2}/results/pbmc_features_C.npy")
    p_pbmc = rf.predict_proba(Xpbmc)[:, 1]

    don = pd.read_csv(f"{BASE}/results/gse194401_donor_census_scored.csv")
    ok = don["resid_sd"].notna().values

    # ---------------- Fig 1: risk distributions ----------------
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.4))
    ax = axes[0]
    rain(ax,
         [p_iso, p_pbmc,
          don.loc[ok & (don.condition == "HT"), "pred"],
          don.loc[ok & (don.condition == "T2D"), "pred"]],
         [MACRON["purple"], MACRON["blue"], MACRON["yellow"], MACRON["orange"]],
         ["islet train", "PBMC 10k", "GSE194401 HT", "GSE194401 T2D"],
         "A  Frozen-model risk scores by cohort")
    ax = axes[1]
    rain(ax,
         [don.loc[ok & (don.condition == "HT") & (don.saturated == 0), "pred"],
          don.loc[ok & (don.condition == "HT") & (don.saturated == 1), "pred"],
          don.loc[ok & (don.condition == "T2D") & (don.saturated == 0), "pred"],
          don.loc[ok & (don.condition == "T2D") & (don.saturated == 1), "pred"]],
         [MACRON["yellow"], MACRON["pink"], MACRON["orange"], MACRON["purple"]],
         ["HT\nnot saturated", "HT\nsaturated",
          "T2D\nnot saturated", "T2D\nsaturated"],
         "B  GSE194401 scores by condition and label")
    fig.tight_layout()
    for ext in ["pdf", "png"]:
        fig.savefig(f"{BASE}/figures/fig_L3_risk_distributions.{ext}",
                    dpi=300 if ext == "png" else None)
    plt.close(fig)

    # ---------------- Fig 2: feature drift panel ----------------
    names = ["acc_sparsity", "ga_sd", "focal_share_raw", "CAI",
             "n_window_peaks", "gene_len", "acc_tot"]
    LOGX = {"ga_sd", "focal_share_raw", "n_window_peaks", "gene_len", "acc_tot"}
    drift = pd.read_csv(f"{BASE}/results/gse194401_feature_drift.csv")
    fig, axes = plt.subplots(2, 4, figsize=(9.2, 4.6))
    axes = axes.ravel()
    for j, nm in enumerate(names):
        ax = axes[j]
        for k, (cond_lab, col) in enumerate([("HT", MACRON["yellow"]),
                                             ("T2D", MACRON["orange"])]):
            v = don.loc[don.condition == cond_lab, nm]
            lo, hi = np.quantile(v, [0.001, 0.999])
            ax.hist(np.clip(v, lo, hi), bins=60,
                    density=True, histtype="step", color=col, lw=1.1,
                    label=f"GSE194401 {cond_lab}")
        if nm in LOGX:
            ax.set_xscale("log")
        r = drift.loc[drift.feature == nm].iloc[0]
        p05, p95 = max(r["islet_p05"], 1e-6), max(r["islet_p95"], 1e-6)
        if nm in LOGX:
            p05, p95 = max(p05, 1e-4), max(p95, 1e-4)
        ax.axvspan(p05, p95, color=MACRON["purple"],
                   alpha=0.18, lw=0, label="islet train p05–p95")
        ax.axvline(max(r["islet_median"], 1e-6), color=MACRON["purple"], lw=1.2)
        ax.set_title(nm, fontsize=8.5)
        ax.tick_params(labelsize=7)
        if j == 0:
            ax.legend(fontsize=6.5, frameon=False)
    axes[-1].axis("off")
    fig.suptitle("Feature drift: islet training reference vs GSE194401 "
                 "(donor grain)", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.96])
    for ext in ["pdf", "png"]:
        fig.savefig(f"{BASE}/figures/fig_L3_feature_drift.{ext}",
                    dpi=300 if ext == "png" else None)
    plt.close(fig)
    print("figures done")


if __name__ == "__main__":
    main()
