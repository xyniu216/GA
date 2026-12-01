"""Paper figures (Macron palette, Times serif, PDF+PNG 300dpi):
fig1 model-family x validation-mode AUC (selected model highlighted)
fig3 feature-set ablation (A->B->C)
fig4 per-held-out-condition LOCO AUC (4 panels)
fig5 PBMC cross-dataset validation (per-cluster AUC + feature drift)
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
FIG = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "figures")
MACRON = {"purple": "#AF7AA1", "pink": "#E7A5C9", "blue": "#76B7B2",
          "yellow": "#EDC948", "orange": "#F28E2B"}
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times", "DejaVu Serif"],
                     "font.size": 10})


def best_cfg(d, extra=("feat_set", "balanced")):
    g = d.groupby(["model"] + list(extra), as_index=False).agg(a=("auc", "mean"))
    return g.loc[g.groupby("model")["a"].idxmax()].set_index("model")


def fig1(loco, m1, m3):
    lb, d1, b3 = best_cfg(loco), best_cfg(m1, ("feat_set",)), best_cfg(m3, ("feat_set",))
    families = sorted(lb["a"].index, key=lambda m: -lb.loc[m, "a"])
    fig, ax = plt.subplots(figsize=(8.4, 5.6))
    mode_col = {"loco": MACRON["purple"], "donor_cv": MACRON["blue"], "bg70": MACRON["yellow"]}
    off = {"loco": 0.22, "donor_cv": 0.0, "bg70": -0.22}
    ypos = {m: i for i, m in enumerate(families[::-1])}
    for mode, dfm in [("loco", lb), ("donor_cv", d1), ("bg70", b3)]:
        for m in families:
            if m in dfm.index:
                ax.scatter(dfm.loc[m, "a"], ypos[m] + off[mode], s=64,
                           color=mode_col[mode], zorder=3, edgecolor="white", linewidth=0.6)
    for m in families:
        if m in lb.index:
            cfg = lb.loc[m]
            sub = loco[(loco.model == m) & (loco.feat_set == cfg.feat_set) &
                       (loco.balanced == cfg.balanced)]
            ax.scatter(sub["auc"], [ypos[m] + off["loco"]] * len(sub), s=11,
                       color=mode_col["loco"], alpha=0.4, zorder=2)
    ax.scatter([], [])
    ax.set_yticks([ypos[m] for m in families])
    labs = []
    for m in families:
        tag = "rf" if m == "rf" else m
        labs.append(f"{tag}  *" if m == "rf" else tag)
    ax.set_yticklabels(labs)
    ax.axvline(0.5, color="grey", lw=0.8, ls="--")
    ax.axvline(0.6, color=MACRON["orange"], lw=0.8, ls=":")
    ax.set_xlim(0.3, 1.0)
    ax.set_xlabel("AUC (best configuration per family; LOCO dots = 4 held-out conditions)")
    ax.set_title("Model family x validation design, donor-level near-saturation risk", fontsize=11)
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], marker="o", ls="", color=mode_col[k], markersize=8,
                      label=lab) for k, lab in
               [("loco", "LOCO (genome-wide, donor-disjoint)"),
                ("donor_cv", "Donor-disjoint CV (within condition)"),
                ("bg70", "70-pair train -> background (original)")]]
    ax.legend(handles=handles, loc="lower left", frameon=False, fontsize=8.5)
    ax.text(0.605, len(families) - 0.4, "0.6", fontsize=8, color=MACRON["orange"])
    ax.text(0.31, len(families) - 0.35, "* selected final model (random forest, C_extended)",
            fontsize=8, color=MACRON["purple"])
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(f"{FIG}/fig1_model_x_mode_auc.pdf")
    fig.savefig(f"{FIG}/fig1_model_x_mode_auc.png", dpi=300)
    plt.close(fig)


def fig3(loco):
    order = ["A_orig3", "B_plusCAI", "C_extended"]
    labs = {"A_orig3": "A: orig 3", "B_plusCAI": "B: +CAI", "C_extended": "C: extended"}
    piv = loco.pivot_table(index=["model", "feat_set"], values="auc", aggfunc="mean")
    models = ["rf", "gbm", "mlp", "ridge", "gam", "glmm_pql"]
    fig, ax = plt.subplots(figsize=(7.6, 4.6))
    width = 0.26
    cols = [MACRON["purple"], MACRON["pink"], MACRON["blue"]]
    x = np.arange(len(models))
    for j, fs in enumerate(order):
        vals = [piv.loc[(m, fs), "auc"] if (m, fs) in piv.index else np.nan for m in models]
        ax.bar(x + (j - 1) * width, vals, width, color=cols[j], label=labs[fs],
               edgecolor="white", linewidth=0.5)
    ax.axhline(0.6, color=MACRON["orange"], lw=0.9, ls=":")
    ax.set_xticks(x)
    ax.set_xticklabels(models, rotation=20, ha="right")
    ax.set_ylim(0.3, 1.0)
    ax.set_ylabel("Mean LOCO AUC")
    ax.set_title("Feature-set ablation (genome-wide LOCO)", fontsize=11)
    ax.legend(frameon=False, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(f"{FIG}/fig3_feature_ablation.pdf")
    fig.savefig(f"{FIG}/fig3_feature_ablation.png", dpi=300)
    plt.close(fig)


def fig4(loco):
    conds = ["ND_F", "ND_M", "T2D_F", "T2D_M"]
    models = ["rf", "gbm", "mlp", "ridge", "lasso", "elasticnet", "firth",
              "glmm_pql", "gam"]
    cmap = plt.cm.get_cmap("tab20")
    fig, axes = plt.subplots(1, 4, figsize=(11.5, 3.6), sharex=True)
    for k, c in enumerate(conds):
        ax = axes[k]
        sub = loco[loco.held_out == c]
        bp = sub.groupby("model").agg(a=("auc", "mean"),
                                      fs=("feat_set", "first")).reindex(models)
        cols = [MACRON["purple"] if m == "rf" else "#BFBFBF" for m in models]
        ax.bar(range(len(models)), bp["a"], color=cols, edgecolor="white", linewidth=0.4)
        ax.axhline(0.6, color=MACRON["orange"], lw=0.8, ls=":")
        ax.set_title(f"held-out {c}", fontsize=10)
        ax.set_xticks(range(len(models)))
        ax.set_xticklabels(models, rotation=60, ha="right", fontsize=7)
        ax.set_ylim(0.2, 1.0)
        if k == 0:
            ax.set_ylabel("LOCO AUC")
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Per-condition external validation (genome-wide LOCO, best config per family)",
                 fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    fig.savefig(f"{FIG}/fig4_per_condition_loco.pdf")
    fig.savefig(f"{FIG}/fig4_per_condition_loco.png", dpi=300)
    plt.close(fig)


def fig5():
    pbmc = pd.read_csv(f"{RES}/pbmc_external.csv")
    drift = pd.read_csv(f"{RES}/pbmc_feature_drift.csv")
    raw = pbmc[pbmc["eval"] == "raw_scale"].set_index("cluster")
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.8),
                             gridspec_kw={"width_ratios": [1, 1.25]})
    ax = axes[0]
    clus = ["B cell", "Monocyte", "NK cell", "T cell"]
    vals = [raw.loc[c, "auc"] for c in clus]
    lo = [raw.loc[c, "lo"] for c in clus]
    hi = [raw.loc[c, "hi"] for c in clus]
    ax.bar(clus, vals, yerr=[np.array(vals) - np.array(lo), np.array(hi) - np.array(vals)],
           color=[MACRON["blue"], MACRON["purple"], MACRON["pink"], MACRON["yellow"]],
           capsize=3, edgecolor="white", linewidth=0.5,
           error_kw=dict(lw=0.8, ecolor="grey"))
    ax.axhline(raw.loc["ALL", "auc"], color=MACRON["orange"], lw=1.0, ls="--")
    ax.text(3.4, raw.loc["ALL", "auc"] + 0.004, f"overall {raw.loc['ALL','auc']:.3f}",
            ha="right", fontsize=8, color=MACRON["orange"])
    ax.axhline(0.6, color="grey", lw=0.8, ls=":")
    ax.set_ylim(0.5, 0.85)
    ax.set_ylabel("AUC (near-saturation, resid_sd < 0.05)")
    ax.set_title("Islet-trained RF (C_extended) -> PBMC 10k", fontsize=10)
    ax.tick_params(axis="x", rotation=20)
    ax.spines[["top", "right"]].set_visible(False)

    ax = axes[1]
    feats = drift["feature"].tolist()
    y = np.arange(len(feats))[::-1]
    for j, (src, col, lab) in enumerate([("islet_median", MACRON["purple"], "islet (train)"),
                                         ("pbmc_median", MACRON["yellow"], "PBMC (test)")]):
        ax.scatter(drift[src], y + (0.18 - 0.36 * j), s=42, color=col, label=lab, zorder=3)
    for _, row in drift.iterrows():
        i = feats.index(row["feature"])
        yy = len(feats) - 1 - i
        ax.plot([row["islet_p05"], row["islet_p95"]], [yy + 0.18, yy + 0.18],
                color=MACRON["purple"], lw=1.0, alpha=0.5)
        ax.plot([row["pbmc_p05"], row["pbmc_p95"]], [yy - 0.18, yy - 0.18],
                color=MACRON["yellow"], lw=1.0, alpha=0.6)
    ax.set_yticks(y)
    ax.set_yticklabels(feats, fontsize=8)
    ax.set_xscale("symlog", linthresh=1)
    ax.set_xlabel("feature value (median; IQR-95% bars, symlog scale)")
    ax.set_title("Feature distribution shift: islet vs PBMC", fontsize=10)
    ax.legend(frameon=False, fontsize=8, loc="lower right")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(f"{FIG}/fig5_pbmc_external.pdf")
    fig.savefig(f"{FIG}/fig5_pbmc_external.png", dpi=300)
    plt.close(fig)


def main():
    loco = pd.read_csv(f"{RES}/mode2_loco_grid.csv").dropna(subset=["auc"])
    m1 = pd.read_csv(f"{RES}/mode1_donorcv_grid.csv").dropna(subset=["auc"])
    m3 = pd.read_csv(f"{RES}/mode3_background_grid.csv")
    m3 = m3[(m3.label == "saturated") & m3.auc.notna()]
    fig1(loco, m1, m3)
    fig3(loco)
    fig4(loco)
    fig5()
    print("figures written")


if __name__ == "__main__":
    main()
