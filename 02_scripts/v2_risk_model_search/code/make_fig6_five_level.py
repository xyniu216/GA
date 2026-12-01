"""Figure 6: five-level external validation matrix (Macron palette, Times serif, PDF+PNG 300dpi).
Main AUC point per level + subset points (per-condition LOCO, HT/T2D, PBMC clusters,
T1D/ND/AAB+). All numbers from L1-L5 result CSVs/READMEs (v2 manuscript Table 5 cont.)."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FIG = "/mnt/data/scATCA/02_scripts/v2_risk_model_search/figures"
MACRON = {"purple": "#AF7AA1", "pink": "#E7A5C9", "blue": "#76B7B2",
          "yellow": "#EDC948", "orange": "#F28E2B"}
plt.rcParams.update({"font.family": "serif", "font.serif": ["Times", "DejaVu Serif"],
                     "font.size": 10})

# (x, tick label, main_auc, (main label dx,dy in pt), [(subset, auc, dx, dy), ...])
levels = [
    (0, "L1\nDonor CV\n(same cohort)", 0.797, (0, 10), []),
    (1, "L2\nLOCO\n(same cohort)", 0.925, (0, -20),
     [("ND_F 0.950", 0.950, -0.34, 5), ("ND_M 0.951", 0.951, -0.10, 16),
      ("T2D_F 0.885", 0.885, 0.08, -17), ("T2D_M 0.914", 0.914, 0.34, 5)]),
    (2, "L3\nGSE194401 islet\n(cross-study)", 0.805, (0, -17),
     [("HT 0.890", 0.890, -0.18, 5), ("T2D 0.776", 0.776, 0.20, -17)]),
    (3, "L4\n10x PBMC 10k\n(cross-tissue)", 0.747, (0, 10),
     [("Mono 0.785", 0.785, -0.38, 5), ("B 0.750", 0.750, -0.14, -17),
      ("T 0.727", 0.727, 0.38, 14), ("NK 0.726", 0.726, 0.16, -17)]),
    (4, "L5\nGSE273594 T1D\n(cross-disease)", 0.830, (-21, -5),
     [("T1D 0.851", 0.851, -0.24, 5), ("ND 0.817", 0.817, 0.24, 14),
      ("AAB+ 0.786", 0.786, 0.26, -17)]),
]

fig, ax = plt.subplots(figsize=(7.4, 4.6))
ax.axhline(0.5, color="#BFBFBF", lw=0.8, ls="--")
ax.axhspan(0.6, 1.0, color=MACRON["yellow"], alpha=0.08)
ax.text(4.44, 0.605, "0.6", fontsize=8, color=MACRON["orange"])

for x, lab, main, (mdx, mdy), subs in levels:
    for slab, sval, dx, dy in subs:
        ax.plot(x + dx, sval, "o", ms=4.5, color=MACRON["blue"], alpha=0.85, zorder=3)
        ax.annotate(slab, (x + dx, sval), textcoords="offset points", xytext=(0, dy),
                    ha="center", fontsize=6.5, color="#4A4A4A", zorder=4)
    ax.plot(x, main, "D", ms=8, color=MACRON["orange"], mec="white", mew=0.8, zorder=5)
    ax.annotate(f"{main:.3f}", (x, main), textcoords="offset points", xytext=(mdx, mdy),
                ha="center", fontsize=8.5, fontweight="bold", color=MACRON["orange"],
                zorder=5)

ax.set_xticks([x for x, *_ in levels])
ax.set_xticklabels([lab for _, lab, *_ in levels], fontsize=8.5)
ax.set_ylabel("AUC (frozen RF + C_extended, no retraining)", fontsize=10)
ax.set_ylim(0.42, 1.03)
ax.set_xlim(-0.55, 4.8)
ax.set_title("Five-level external validation of the near-saturation risk model", fontsize=11)
handles = [plt.Line2D([], [], marker="D", ls="", color=MACRON["orange"], ms=8,
                      label="Level AUC (main)"),
           plt.Line2D([], [], marker="o", ls="", color=MACRON["blue"], ms=5,
                      label="Subset AUC")]
ax.legend(handles=handles, loc="lower left", frameon=False, fontsize=8.5)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig(f"{FIG}/fig6_five_level_validation.pdf")
fig.savefig(f"{FIG}/fig6_five_level_validation.png", dpi=300)
print("saved fig6_five_level_validation")
