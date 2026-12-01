"""Self-test of l5_census_features.py machinery on the known-good 10x PBMC h5.
Not part of L5 results; validates load/QC/GA/census/feature code paths."""
import os
import sys
import time
import numpy as np
import pandas as pd

sys.path.insert(0, "/mnt/data/scATCA/02_scripts/v2_risk_model_search/L5_external/code")
sys.path.insert(0, "/mnt/data/scATCA/02_scripts/v2_risk_model_search/code")
import l5_census_features as L
from common import FEAT_SETS, build_features

PBMC = "/mnt/data/scATCA/01_data/external_datasets/10x_pbmc_10k/pbmc_granulocyte_sorted_10k_filtered_feature_bc_matrix.h5"


def main():
    t0 = time.time()
    L.DONORS = {"PBMC_TEST": "x"}
    import l5_census_features
    h5dir = "/tmp/pbmc_l5_test"
    os.makedirs(h5dir, exist_ok=True)
    dst = os.path.join(h5dir, "GSMTEST_pbmc.h5")
    if not os.path.exists(dst):
        os.symlink(PBMC, dst)
    gene_tsv = pd.read_csv(L.GENE_TSV, sep="\t")
    rng = np.random.default_rng(42)
    rna, atac = L.load_donor(h5dir, t0)
    cl = L.annotate(rna)
    print("cell types:", pd.Series(np.asarray(cl)).value_counts().to_dict())
    A, gene_names, parts = L.build_ga(atac, gene_tsv)
    print(f"incidence nnz={A.nnz} ({time.time()-t0:.0f}s)")
    ga_raw = (A @ atac.X.T).T.tocsr()
    ga_norm = L.log1p_cpm(ga_raw)
    atac_norm = L.log1p_cpm(atac.X)
    ce, pg, pp = L.census_fits(ga_norm, atac_norm, A, gene_names,
                               atac.var_names.to_numpy(), rng)
    print(f"census rows {len(ce)} pos={(ce.resid_sd<0.05).mean():.3f} ({time.time()-t0:.0f}s)")
    pdf = L.compute_features(atac, ga_norm, parts, A, pg, pp, gene_names,
                             atac.var_names.to_numpy(), rna.shape[0])
    X = build_features(pdf, FEAT_SETS["C_extended"])
    print("features", X.shape, "finite", np.isfinite(X).all())
    print(pdf.describe().loc[["mean", "50%"]].T.round(4))
    print("OK", time.time() - t0)


if __name__ == "__main__":
    main()
