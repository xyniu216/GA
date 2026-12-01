"""§3.12 update: RF near-saturation risk score vs real-RNA coupling orthogonality.

Scores every islet census row (clean donor-level rescue matrices, same data the
final model was trained on) with results/final_model_v2.joblib (RF, C_extended,
18 features, feature_spec order identical to common.FEAT_SETS['C_extended']),
then tests whether the 49 real-RNA-coupled pairs (step4_accessibility_recalc/
tiered_validity_report.csv, coupled == TRUE) carry elevated scores vs the
genome-wide background (Mann-Whitney U, two-sided; effect size = rank-biserial
= 2*AUC - 1). Also reports the score percentiles of the 19 legacy GA hits
(step9_external_replication/results/hits_19.csv) as the historical comparator.
Outputs results/rf_score_coupling_orthogonality.csv.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import pandas as pd
import joblib
from scipy import stats

from common import (Data, COND_ORDER, FEAT_SETS, build_features,
                    add_derived_columns, SEED)

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
TIER = "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step4_accessibility_recalc/results/tiered_validity_report.csv"
HITS19 = "/mnt/data/scATCA/02_scripts/stage2_lmm_peak2gene/step9_external_replication/results/hits_19.csv"


def main():
    d = joblib.load(f"{RES}/final_model_v2.joblib")
    model = d["model"]
    assert d["feature_spec"] == FEAT_SETS["C_extended"]

    D = Data()
    df = add_derived_columns(D.census, D)
    df["saturated"] = (df["resid_sd"] < 0.05).astype(int)
    df["CAI"] = df["CAI"].fillna(0.0)
    X = build_features(df, d["feature_spec"])
    df["rf_score"] = model.predict_proba(X)[:, 1]
    print(f"scored {len(df)} rows; prevalence {df.saturated.mean():.3f}", flush=True)

    tier = pd.read_csv(TIER)
    coupled49 = set(tier.loc[tier.coupled == True, "pair_id"])
    hits19 = set(pd.read_csv(HITS19)["pair_id"])
    cand70 = set(D.cand70)
    print(f"coupled49 in census pairs: {np.mean([p in set(D.pairs.pair_id) for p in coupled49]):.3f}; "
          f"hits19 in census: {np.mean([p in set(D.pairs.pair_id) for p in hits19]):.3f}")
    print(f"overlap coupled49 & hits19: {len(coupled49 & hits19)}")

    is49 = df.pair_id.isin(coupled49).values
    is19 = df.pair_id.isin(hits19).values
    is70 = df.pair_id.isin(cand70).values

    rows = []
    bg_all = ~is49  # background: every row not belonging to the 49 coupled pairs
    s49 = df.rf_score.values[is49]
    sb = df.rf_score.values[bg_all]

    def mwu(a, b):
        U, p = stats.mannwhitneyu(a, b, alternative="two-sided", method="asymptotic")
        # rank-biserial via AUC (ties/2)
        from common import auc_delong
        auc = auc_delong(np.concatenate([a, b]),
                         np.concatenate([np.ones(len(a)), np.zeros(len(b))]))[0]
        return U, p, 2 * auc - 1, auc

    U, p, rbc, auc = mwu(s49, sb)
    rows.append(dict(comparison="coupled49_vs_background_allrows",
                     group_n=len(s49), bg_n=len(sb),
                     group_median_score=np.median(s49), bg_median_score=np.median(sb),
                     mannwhitney_U=U, p_value=p, effect_rank_biserial=rbc,
                     auc_group_over_bg=auc))
    # sensitivity: background excluding all 70 candidate pairs
    bg2 = ~(is49 | is70)
    sb2 = df.rf_score.values[bg2]
    U2, p2, rbc2, auc2 = mwu(s49, sb2)
    rows.append(dict(comparison="coupled49_vs_background_excl70",
                     group_n=len(s49), bg_n=len(sb2),
                     group_median_score=np.median(s49), bg_median_score=np.median(sb2),
                     mannwhitney_U=U2, p_value=p2, effect_rank_biserial=rbc2,
                     auc_group_over_bg=auc2))
    # per-condition
    cond = df.condition.values
    for c in COND_ORDER:
        m49 = is49 & (cond == c)
        mbg = bg_all & (cond == c)
        if m49.sum() < 5 or mbg.sum() < 100:
            continue
        a, b = df.rf_score.values[m49], df.rf_score.values[mbg]
        Uc, pc, rbcc, aucc = mwu(a, b)
        rows.append(dict(comparison=f"coupled49_vs_bg:{c}", group_n=len(a), bg_n=len(b),
                         group_median_score=np.median(a), bg_median_score=np.median(b),
                         mannwhitney_U=Uc, p_value=pc, effect_rank_biserial=rbcc,
                         auc_group_over_bg=aucc))
    # 19 legacy GA hits: score percentile within background
    s19 = df.rf_score.values[is19]
    pct = stats.rankdata(sb).astype(float) / len(sb) * 100  # percentile of bg values
    hit_pct = np.searchsorted(np.sort(sb), s19, side="right") / len(sb) * 100
    rows.append(dict(comparison="hits19_score_percentile_in_background",
                     group_n=len(s19), bg_n=len(sb),
                     group_median_score=np.median(s19), bg_median_score=np.median(sb),
                     median_percentile=np.median(hit_pct),
                     p05_percentile=np.quantile(hit_pct, .05),
                     p95_percentile=np.quantile(hit_pct, .95)))
    out = pd.DataFrame(rows)
    out.to_csv(f"{RES}/rf_score_coupling_orthogonality.csv", index=False)
    pd.set_option("display.width", 250)
    print(out.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
