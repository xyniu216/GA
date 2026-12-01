"""L5 figures (Macron palette, Times serif, PDF + PNG 300dpi).

Fig 1: predicted score distribution by disease group (ND / ND AAB+ / T1D)
       with observed saturation prevalence reference.
Fig 2: feature-drift panel: per-base-feature quantiles, islet training vs L5 (T1D pancreas).
Fig 3: saturation prevalence & mean score per donor, colored by group.
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, "/mnt/data/scATCA/02_scripts/v2_risk_model_search/code")
from common import Data, add_derived_columns, COND_ORDER  # noqa: E402

BASE = "/mnt/data/scATCA/02_scripts/v2_risk_model_search/L5_external"
RES = os.path.join(BASE, "results")
FIG = os.path.join(BASE, "figures")
os.makedirs(FIG, exist_ok=True)

MACRON = {"purple": "#AF7AA1", "pink": "#E7A5C9", "blue": "#76B7B2",
          "yellow": "#EDC948", "orange": "#F28E2B"}
GROUP_COLORS = {"ND": MACRON["blue"], "ND_AAB+": MACRON["yellow"],
                "T1D": MACRON["orange"]}

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["Times", "Times New Roman", "DejaVu Serif"],
    "font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
    "figure.dpi": 300,
})


def save(fig, name):
    fig.savefig(os.path.join(FIG, f"{name}.pdf"), bbox_inches="tight")
    fig.savefig(os.path.join(FIG, f"{name}.png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("saved", name)


def fig1(scored):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8))
    ax = axes[0]
    bins = np.linspace(0, 1, 61)
    for g, c in GROUP_COLORS.items():
        sub = scored.loc[scored.group == g, "score"]
        ax.hist(sub, bins=bins, density=True, histtype="step", color=c, lw=1.2,
                label=f"{g} (n={len(sub):,})")
    ax.set_xlabel("Frozen-model predicted saturation risk")
    ax.set_ylabel("Density")
    ax.legend(frameon=False, fontsize=7)
    ax.set_title("A", loc="left", fontweight="bold")
    ax = axes[1]
    stats = (scored.groupby("group")["saturated"]
             .agg(["mean", "count"]).reindex(list(GROUP_COLORS)))
    x = np.arange(len(stats))
    ax.bar(x, stats["mean"], 0.55,
           color=[GROUP_COLORS[g] for g in stats.index], alpha=0.9)
    for xi, (m, n) in enumerate(zip(stats["mean"], stats["count"])):
        ax.text(xi, m + 0.01, f"{m:.3f}\n(n={n:,})", ha="center", fontsize=7)
    ax.set_xticks(x, stats.index)
    ax.set_ylabel("Observed saturation rate\n(resid_sd < 0.05)")
    ax.set_title("B", loc="left", fontweight="bold")
    fig.tight_layout()
    save(fig, "fig1_score_distribution")


def fig2(feats_l5):
    D = Data()
    iso = add_derived_columns(D.census, D)
    iso["CAI"] = iso["CAI"].fillna(0.0)
    names = ["acc_sparsity", "ga_sd", "focal_share_raw", "CAI",
             "n_window_peaks", "gene_len", "acc_tot"]
    qs = np.linspace(0.05, 0.95, 19)
    fig, axes = plt.subplots(2, 4, figsize=(7.2, 3.6))
    axes = axes.ravel()
    for j, nm in enumerate(names):
        ax = axes[j]
        a = np.quantile(iso[nm].values, qs)
        b = np.quantile(feats_l5[nm].values, qs)
        ax.plot(a, qs, color=MACRON["purple"], lw=1.2, label="islet (train)")
        ax.plot(b, qs, color=MACRON["orange"], lw=1.2, label="T1D pancreas (L5)")
        ax.set_title(nm, fontsize=8)
        ax.tick_params(labelsize=6)
        if j == 0:
            ax.legend(frameon=False, fontsize=6, loc="upper left")
    axes[-1].axis("off")
    fig.suptitle("Feature quantile drift: training islet census vs L5 T1D pancreas",
                 fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    save(fig, "fig2_feature_drift")


def fig3(scored):
    order = (scored.groupby("donor")["saturated"].mean().sort_values().index)
    fig, ax = plt.subplots(figsize=(5.2, 3.0))
    x = np.arange(len(order))
    prev = scored.groupby("donor")["saturated"].mean().loc[order]
    msc = scored.groupby("donor")["score"].mean().loc[order]
    grp = scored.groupby("donor")["group"].first().loc[order]
    grp = grp.fillna("unknown")
    ax.bar(x - 0.2, prev, 0.38,
           color=[GROUP_COLORS.get(g, MACRON["purple"]) for g in grp],
           label="observed saturation rate")
    ax.bar(x + 0.2, msc, 0.38, color=MACRON["pink"], label="mean predicted score")
    ax.set_xticks(x, [f"{d}\n({g})" for d, g in grp.items()], fontsize=6)
    ax.set_ylabel("rate / score")
    ax.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    save(fig, "fig3_donor_saturation")


def main():
    scored = pd.read_csv(os.path.join(RES, "l5_scored.csv"))
    feats = pd.read_csv(os.path.join(RES, "l5_features.csv"))
    fig1(scored)
    fig2(feats)
    fig3(scored)


if __name__ == "__main__":
    main()
