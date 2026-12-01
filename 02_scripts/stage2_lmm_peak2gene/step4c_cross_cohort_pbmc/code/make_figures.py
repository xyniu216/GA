#!/usr/bin/env python
"""step4c figures: PBMC near-saturation census + GA vs RNA correlation."""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BASE = "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step4c_cross_cohort_pbmc"
RES = os.path.join(BASE, "results")
FIG = os.path.join(BASE, "figures")

COLORS = ["#AF7AA1", "#E7A5C9", "#76B7B2", "#EDC948", "#F28E2B"]
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "Times", "Nimbus Roman", "DejaVu Serif"],
    "font.size": 10,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.8,
    "figure.dpi": 300,
})

census = pd.read_csv(os.path.join(RES, "pbmc_saturation_census.csv"))
cor = pd.read_csv(os.path.join(RES, "pbmc_ga_vs_rna_correlations.csv"))
with open(os.path.join(RES, "pbmc_summary.json")) as f:
    summary = json.load(f)

# --- Fig 1: resid SD distribution per cluster ---
clusters = sorted(census["cluster"].unique(), key=lambda c: -len(census[census["cluster"] == c]))
fig, axes = plt.subplots(1, len(clusters), figsize=(7, 4.5), sharey=True)
if len(clusters) == 1:
    axes = [axes]
for ax, ct, col in zip(axes, clusters, COLORS):
    vals = census.loc[census["cluster"] == ct, "resid_sd"].dropna()
    ax.hist(vals, bins=80, color=col, alpha=0.9, edgecolor="white", linewidth=0.3)
    ax.axvline(0.05, color="black", ls="--", lw=1)
    rate = (vals < 0.05).mean()
    ax.set_title(f"{ct}\nnear-saturation {rate:.1%}", fontsize=9)
    # inset: zoom into the near-saturation spike
    axins = ax.inset_axes([0.45, 0.45, 0.53, 0.5])
    axins.hist(vals, bins=np.linspace(0, 0.3, 61), color=col, alpha=0.9,
               edgecolor="white", linewidth=0.3)
    axins.axvline(0.05, color="black", ls="--", lw=0.8)
    axins.set_title("zoom: 0\u20130.3", fontsize=7)
    axins.tick_params(labelsize=6)
    axins.spines["top"].set_visible(False)
    axins.spines["right"].set_visible(False)
fig.text(0.5, 0.02, "Residual SD (OLS GA ~ accessibility)", ha="center")
axes[0].set_ylabel("Pairs")
fig.suptitle("GeneActivity near-saturation census \u2014 10x PBMC 10k multiome (independent cohort)", fontsize=10)
fig.tight_layout(rect=[0, 0.04, 1, 0.94])
fig.savefig(os.path.join(FIG, "fig12_pbmc_residSD_distribution.pdf"))
fig.savefig(os.path.join(FIG, "fig12_pbmc_residSD_distribution.png"), dpi=300)
plt.close(fig)

# --- Fig 2: GA vs true RNA correlation ---
fig, ax = plt.subplots(figsize=(7, 4.5))
r = cor["pearson_r"].dropna()
ax.hist(r, bins=80, color=COLORS[2], alpha=0.9, edgecolor="white", linewidth=0.3)
ax.axvline(0.5, color=COLORS[4], ls="--", lw=1)
ax.axvline(-0.5, color=COLORS[4], ls="--", lw=1)
ax.axvline(r.median(), color="black", ls="-", lw=1)
ax.set_xlabel("Pearson r (GeneActivity vs true RNA, cell level)")
ax.set_ylabel("Genes")
ax.set_title("GA vs true RNA across all cells — 10x PBMC 10k multiome\n"
             f"median r = {r.median():.3f}, |r|>0.5: {(r.abs() > 0.5).mean():.1%}",
             fontsize=10)
fig.tight_layout()
fig.savefig(os.path.join(FIG, "fig12_ga_vs_rna_cor.pdf"))
fig.savefig(os.path.join(FIG, "fig12_ga_vs_rna_cor.png"), dpi=300)
plt.close(fig)

print("figures written to", FIG)
