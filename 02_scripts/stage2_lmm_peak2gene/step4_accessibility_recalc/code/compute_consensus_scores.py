#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Compute the six-source consensus evidence score for the 70 peak-gene pairs
(SI Table S14 note; main text section on evidence grading).

Six independent evidence sources, each scored 0/1 per pair:
  1. s_realrna      real-RNA pooled coupling p < 0.05
                    (tableS1_three_layer_comparison.csv: realrna_pooled_p)
  2. s_scent_tier2  SCENT tier-2 nominal p < 0.05
                    (SCENT_tier2_locus_results.csv: p; same operationalization
                     as run_corrections_benchmark.R)
  3. s_acc_nominal  accessibility-as-outcome interaction nominal p < 0.05
                    (tableS1_three_layer_comparison.csv: acc_interact_p)
  4. s_eb_fdr       empirical-Bayes-shrunk interaction FDR < 0.05
                    (corrections_benchmark.csv: fdr_p_shrunk)
  5. s_boot_fdr     residual-bootstrap interaction FDR < 0.05
                    (corrections_benchmark.csv: fdr_p_boot)
  6. s_loo          leave-one-donor-out stability > 0.8
                    (loo_stability_realrna.csv: stability)

Output: results/consensus_scores_70pairs.csv (one row per pair, component
scores, consensus_score, and the underlying statistics for audit).

Run from anywhere; paths resolve relative to this script's location
(step4_accessibility_recalc/code/).
"""
from pathlib import Path

import pandas as pd

BASE = Path(__file__).resolve().parent.parent          # step4_accessibility_recalc/
RES = BASE / "results"
SCENT_RES = BASE.parent / "step4_scent_crossvalidation" / "results"


def main() -> None:
    s1 = pd.read_csv(RES / "tableS1_three_layer_comparison.csv")
    cor = pd.read_csv(RES / "corrections_benchmark.csv")
    loo = pd.read_csv(RES / "loo_stability_realrna.csv")
    scent = pd.read_csv(SCENT_RES / "SCENT_tier2_locus_results.csv")
    old = pd.read_csv(RES / "old_vs_new_hit_comparison.csv")

    df = s1[["pair_id", "gene", "peak", "realrna_pooled_p", "acc_interact_p"]].copy()
    df = df.merge(cor[["pair_id", "fdr_p_shrunk", "fdr_p_boot"]], on="pair_id", how="left")
    df = df.merge(loo[["pair_id", "stability"]], on="pair_id", how="left")
    df = df.merge(scent[["pair_id", "p"]].rename(columns={"p": "scent_tier2_p"}),
                  on="pair_id", how="left")
    assert len(df) == 70, f"expected 70 pairs, got {len(df)}"

    df["s_realrna"] = (df["realrna_pooled_p"] < 0.05).astype(int)
    df["s_scent_tier2"] = (df["scent_tier2_p"] < 0.05).astype(int)
    df["s_acc_nominal"] = (df["acc_interact_p"] < 0.05).astype(int)
    df["s_eb_fdr"] = (df["fdr_p_shrunk"] < 0.05).astype(int)
    df["s_boot_fdr"] = (df["fdr_p_boot"] < 0.05).astype(int)
    df["s_loo"] = (df["stability"] > 0.8).astype(int)

    components = ["s_realrna", "s_scent_tier2", "s_acc_nominal",
                  "s_eb_fdr", "s_boot_fdr", "s_loo"]
    df["consensus_score"] = df[components].sum(axis=1)

    old_genes = set(old.loc[old["in_old"] == True, "gene"])  # noqa: E712
    df["is_old_hit"] = df["gene"].isin(old_genes)

    out = df[["pair_id", "gene", "peak"] + components + ["consensus_score",
             "realrna_pooled_p", "scent_tier2_p", "acc_interact_p",
             "fdr_p_shrunk", "fdr_p_boot", "stability", "is_old_hit"]]
    out = out.sort_values(["consensus_score", "pair_id"],
                          ascending=[False, True]).reset_index(drop=True)
    dest = RES / "consensus_scores_70pairs.csv"
    out.to_csv(dest, index=False)

    dist = out["consensus_score"].value_counts().sort_index().to_dict()
    print(f"wrote {dest} ({len(out)} pairs)")
    print("score distribution:", {k: dist.get(k, 0) for k in range(7)})
    print("pairs with score >= 5:",
          out.loc[out["consensus_score"] >= 5, "gene"].tolist())
    print("old-hit max score:",
          int(out.loc[out["is_old_hit"], "consensus_score"].max()))


if __name__ == "__main__":
    main()
