"""Common utilities: data loading, metrics, model factory for v2 risk-model search."""
import os
import numpy as np
import pandas as pd

DATA = "/mnt/data/scATCA/02_scripts/v2_risk_model_search/results/data"
RES = "/mnt/data/scATCA/02_scripts/v2_risk_model_search/results"
COND_ORDER = ["ND_F", "ND_M", "T2D_F", "T2D_M"]
CORE3 = ["acc_sparsity", "ga_sd", "focal_share_raw"]
SEED = 42

_macron = {"purple": "#AF7AA1", "pink": "#E7A5C9", "blue": "#76B7B2",
           "yellow": "#EDC948", "orange": "#F28E2B"}


# ---------------------------------------------------------------- data
class Data:
    """Lazily-loaded shared data bundle."""

    def __init__(self):
        self.census = pd.read_csv(f"{DATA}/census_clean.tsv.gz", sep="\t")
        self.pairs = pd.read_csv(f"{DATA}/pairs.tsv", sep="\t")
        self.donor_meta = pd.read_csv(f"{DATA}/donor_meta.csv")
        self.gene_windows = pd.read_csv(f"{DATA}/gene_windows.tsv", sep="\t")
        self.ga_names = pd.read_csv(f"{DATA}/ga_rownames.tsv", sep="\t")["name"].values
        self.win_names = pd.read_csv(f"{DATA}/winrownames.tsv", sep="\t")["name"].values
        self.cand70 = pd.read_csv(f"{DATA}/candidate_pairs70.tsv", sep="\t")["pair_id"].values
        self._cache = {}

    def mat(self, name):
        if name not in self._cache:
            self._cache[name] = np.load(f"{DATA}/{name}.npy")
        return self._cache[name]

    @property
    def norm_counts(self):
        """dense 406890 x 41 matrix, log1p(CPM*1e4) per donor (CAI input)."""
        if "norm" not in self._cache:
            ij = np.load(f"{DATA}/norm_ij.npy")
            x = np.load(f"{DATA}/norm_x.npy").ravel()
            dims = tuple(map(int, open(f"{DATA}/norm_dims.txt").read().split()))
            m = np.zeros(dims)
            m[ij[:, 0].astype(np.int64), ij[:, 1].astype(np.int64)] = x
            self._cache["norm"] = m
        return self._cache["norm"]

    @property
    def peaks(self):
        if "peaks" not in self._cache:
            self._cache["peaks"] = pd.read_csv(f"{DATA}/peaks_gr.tsv.gz", sep="\t")
        return self._cache["peaks"]

    def pair_index(self):
        """arrays aligned to census row order: ga row idx, win row idx per pair."""
        if "pidx" not in self._cache:
            g_map = pd.Series(np.arange(len(self.ga_names)), index=self.ga_names)
            w_map = pd.Series(np.arange(len(self.win_names)), index=self.win_names)
            # map every census row to its pair by pair_id (robust to row order)
            pmap = pd.Series(np.arange(len(self.pairs)), index=self.pairs["pair_id"].values)
            pi = pmap.loc[self.census["pair_id"].values].values
            cond = self.census["condition"].values
            self._cache["pidx"] = (g_map.loc[self.pairs["gene"].values].values[pi],
                                   w_map.loc[self.pairs["gene"].values].values[pi],
                                   pd.Categorical(cond, categories=COND_ORDER).codes,
                                   pi)
        return self._cache["pidx"]

    def window_peak_lists(self, cap=50):
        """For each gene in win_names: 0-based indices of peaks (norm_counts rows)
        inside first-reduced-range +/- 2kb window; capped deterministically
        (numpy seed 42 per gene, mirroring census convention). Returns
        (lists, uncapped_counts)."""
        if "wpl" not in self._cache:
            pk = self.peaks
            gw = self.gene_windows.set_index("gene").loc[self.win_names]
            lists, cnts = [], np.zeros(len(gw), dtype=np.int64)
            order = np.argsort(pk["start"].values)
            pk_s = pk["start"].values[order]
            pk_e = pk["end"].values
            pk_c = pk["chr"].values
            for i, (g, row) in enumerate(gw.iterrows()):
                m_sorted = pk_c[order] == row["chr"]
                sub = order[m_sorted]                 # original idx, sorted by start
                n_le = np.searchsorted(pk_s[m_sorted], row["end"], side="right")
                cand = sub[:n_le]                     # peaks with start <= window_end
                w = cand[pk_e[cand] >= row["start"]]  # and end >= window_start
                cnts[i] = len(w)
                if len(w) > cap:
                    w = np.random.default_rng(SEED + i).permutation(w)[:cap]
                lists.append(np.sort(w))
            self._cache["wpl"] = (lists, cnts)
        return self._cache["wpl"]

    def cai(self, gene_idx, donor_idx):
        """mean |r| among window peaks over the given donors, per gene.
        gene_idx: array of rows into win_names. Returns vector, NA (<2 peaks) as nan."""
        nc = self.norm_counts
        lists, _ = self.window_peak_lists()
        out = np.full(len(gene_idx), np.nan)
        D = nc[:, donor_idx]
        for k, gi in enumerate(gene_idx):
            w = lists[gi]
            if len(w) < 2:
                continue
            sub = D[w, :]  # n_peaks x n_donors
            # pearson corr across donors, pairwise.complete.obs analog:
            sd = sub.std(axis=1, ddof=1)
            ok = sd > 0
            if ok.sum() < 2:
                continue
            sub = sub[ok]
            sd = sd[ok]
            z = (sub - sub.mean(axis=1, keepdims=True)) / sd[:, None]
            cc = (z @ z.T) / sub.shape[1]
            iu = np.triu_indices_from(cc, k=1)
            out[k] = np.abs(cc[iu]).mean()
        return out


# ---------------------------------------------------------------- metrics
def auc_delong(score, label):
    """AUC with DeLong 95% CI. Returns (auc, lo, hi)."""
    s = np.asarray(score, dtype=float)
    y = np.asarray(label).astype(int)
    ok = np.isfinite(s) & np.isfinite(y)
    s, y = s[ok], y[ok]
    pos, neg = s[y == 1], s[y == 0]
    m, n = len(pos), len(neg)
    if m == 0 or n == 0:
        return np.nan, np.nan, np.nan
    order = np.argsort(np.concatenate([pos, neg]))
    ranks = np.empty(m + n)
    ranks[order] = np.arange(1, m + n + 1)
    # tie correction: corrected rank = first_pos(1-based) + (cnt-1)/2
    allv = np.concatenate([pos, neg])
    uniq, inv, cnt = np.unique(allv, return_inverse=True, return_counts=True)
    first = np.searchsorted(np.sort(allv), uniq)  # 0-based first position
    ranks = (first[inv] + 1) + (cnt[inv] - 1) / 2.0
    rp, rn = ranks[:m], ranks[m:]
    auc = (rp.sum() - m * (m + 1) / 2) / (m * n)
    # DeLong variance via exact placements (handles ties):
    # V10(i) = placement of positive i among negatives; V01(j) = placement of
    # negative j among positives; var = var(V10)/m + var(V01)/n
    ys = np.sort(neg)
    l = np.searchsorted(ys, pos, side="left")
    r = np.searchsorted(ys, pos, side="right")
    v10 = (l + r) / 2.0 / n
    xs = np.sort(pos)
    l2 = np.searchsorted(xs, neg, side="left")
    r2 = np.searchsorted(xs, neg, side="right")
    v01 = (l2 + r2) / 2.0 / m
    var = np.var(v10, ddof=1) / m + np.var(v01, ddof=1) / n
    se = np.sqrt(var)
    from math import log
    lo = auc - 1.96 * se
    hi = auc + 1.96 * se
    return auc, max(lo, 0.0), min(hi, 1.0)


def calibration(y, p):
    """Brier, calibration intercept & slope (logistic recalibration)."""
    y = np.asarray(y).astype(int)
    p = np.clip(np.asarray(p, dtype=float), 1e-6, 1 - 1e-6)
    brier = np.mean((p - y) ** 2)
    z = np.log(p / (1 - p))
    eps = np.where(np.abs(z) > 30, np.sign(z) * 30, z)
    X = np.column_stack([np.ones(len(y)), eps])
    beta = _irls_logistic(X, y, maxit=50)
    return brier, beta[0], beta[1]


def _irls_logistic(X, y, maxit=50, ridge=1e-6):
    beta = np.zeros(X.shape[1])
    for _ in range(maxit):
        eta = X @ beta
        mu = 1 / (1 + np.exp(-np.clip(eta, -30, 30)))
        W = np.maximum(mu * (1 - mu), 1e-8)
        H = X.T @ (X * W[:, None]) + ridge * np.eye(X.shape[1])
        g = X.T @ (y - mu) - ridge * beta
        step = np.linalg.solve(H, g)
        beta = beta + step
        if np.max(np.abs(step)) < 1e-8:
            break
    return beta


# ---------------------------------------------------------------- Firth logistic
def firth_logistic_fit(X, y, maxit=200, tol=1e-6):
    """Firth (1993) penalized MLE via IRLS with Jeffreys prior.
    X should NOT include intercept; one is added. Returns (beta incl. intercept, converged)."""
    n, p = X.shape
    Xd = np.column_stack([np.ones(n), X]).astype(float)
    y = np.asarray(y).astype(float)
    beta = np.zeros(p + 1)
    for it in range(maxit):
        eta = np.clip(Xd @ beta, -30, 30)
        pi = 1 / (1 + np.exp(-eta))
        W = np.maximum(pi * (1 - pi), 1e-10)
        XtW = Xd.T * W
        H = XtW @ Xd
        Hinv = np.linalg.inv(H + 1e-10 * np.eye(p + 1))
        # h_i = W_i * x_i' Hinv x_i
        h = W * np.einsum("ij,jk,ik->i", Xd, Hinv, Xd)
        U = Xd.T @ (y - pi + h * (0.5 - pi))
        step = Hinv @ U
        beta_new = beta + step
        if np.max(np.abs(beta_new - beta)) < tol:
            beta = beta_new
            return beta, True
        beta = beta_new
    return beta, False


def firth_predict(beta, X):
    Xd = np.column_stack([np.ones(len(X)), X]).astype(float)
    eta = np.clip(Xd @ beta, -30, 30)
    return 1 / (1 + np.exp(-eta))


# ---------------------------------------------------------------- GLMM (PQL)
class GLMMPQL:
    """Logistic mixed model with random intercept per group, PQL via
    iteratively reweighted penalized backfitting. Estimand: row-level
    P(saturated | features, pair) with pair-specific baseline."""

    def __init__(self, n_iter=30):
        self.n_iter = n_iter

    def fit(self, X, y, groups):
        X = np.asarray(X, float)
        self._mu, self._sd = X.mean(0), X.std(0)
        self._sd[self._sd == 0] = 1.0
        Xd = np.column_stack([np.ones(len(X)), (X - self._mu) / self._sd])
        y = np.asarray(y, float)
        g = np.asarray(groups)
        gu = np.unique(g)
        gmap = pd.Series(np.arange(len(gu)), index=gu)
        gi = gmap.loc[g].values
        b = np.zeros(len(gu))
        beta = np.zeros(Xd.shape[1])
        sig2 = 1.0
        for it in range(self.n_iter):
            eta = Xd @ beta + b[gi]
            mu = 1 / (1 + np.exp(-np.clip(eta, -30, 30)))
            W = np.maximum(mu * (1 - mu), 1e-8)
            # update beta (marginalized)
            Xm = Xd
            H = Xm.T @ (Xm * W[:, None])
            gvec = Xm.T @ (y - mu) * 1.0
            beta_new = beta + np.linalg.solve(H + 1e-8 * np.eye(Xm.shape[1]),
                                              Xm.T @ (y - mu) - 0 * beta)
            # update random effects one group at a time (ridge form)
            eta = Xd @ beta_new + b[gi]
            mu = 1 / (1 + np.exp(-np.clip(eta, -30, 30)))
            W = np.maximum(mu * (1 - mu), 1e-8)
            resid = y - mu
            for j in np.random.default_rng(0).permutation(len(gu)):
                m = gi == j
                num = resid[m].sum()
                den = W[m].sum() + 1.0 / max(sig2, 1e-6)
                delta = num / den
                b[j] += delta
                eta[m] += delta
                mu[m] = 1 / (1 + np.exp(-np.clip(eta[m], -30, 30)))
                resid[m] = y[m] - mu[m]
            # variance component (method of moments)
            sig2 = max(np.mean(b ** 2), 1e-6)
            if np.max(np.abs(beta_new - beta)) < 1e-6:
                beta = beta_new
                break
            beta = beta_new
        self.beta, self.b, self.gmap, self.sig2 = beta, b, gmap, sig2
        return self

    def predict(self, X, groups=None):
        X = np.asarray(X, float)
        Xd = np.column_stack([np.ones(len(X)), (X - self._mu) / self._sd])
        eta = Xd @ self.beta
        if groups is not None:
            g = np.asarray(groups)
            known = pd.Series(g).isin(self.gmap.index).values
            bi = np.zeros(len(g))
            bi[known] = self.b[self.gmap.loc[g[known]].values]
            eta = eta + bi
        return 1 / (1 + np.exp(-np.clip(eta, -30, 30)))


# ---------------------------------------------------------------- models
def make_model(name, balanced=False, seed=SEED):
    """Return (fit_fn(Xtr,ytr,groups)->predict_fn(Xte,groups), supports_groups)."""
    from sklearn.linear_model import LogisticRegression
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.neural_network import MLPClassifier
    from sklearn.ensemble import HistGradientBoostingClassifier
    from sklearn.pipeline import make_pipeline
    from sklearn.preprocessing import StandardScaler, SplineTransformer
    from sklearn.linear_model import LogisticRegression as LR

    cw = "balanced" if balanced else None
    scale = False
    if name == "ridge":
        m = LogisticRegression(penalty="l2", C=1.0, max_iter=2000, class_weight=cw)
        scale = True
    elif name == "lasso":
        m = LogisticRegression(penalty="l1", solver="saga", C=0.1, max_iter=3000,
                               class_weight=cw, n_jobs=1)
        scale = True
    elif name == "elasticnet":
        m = LogisticRegression(penalty="elasticnet", solver="saga", l1_ratio=0.5,
                               C=0.1, max_iter=3000, class_weight=cw)
        scale = True
    elif name == "rf":
        m = RandomForestClassifier(n_estimators=300, n_jobs=10, random_state=seed,
                                   class_weight=cw, min_samples_leaf=5)
    elif name == "gbm":
        m = HistGradientBoostingClassifier(max_iter=250, learning_rate=0.08,
                                           max_leaf_nodes=31, random_state=seed,
                                           class_weight=cw, early_stopping=False)
    elif name == "mlp":
        m = MLPClassifier(hidden_layer_sizes=(64, 32), alpha=1.0, max_iter=400,
                          random_state=seed, early_stopping=True)
        scale = True
    elif name == "gam":
        m = make_pipeline(SplineTransformer(n_knots=5, degree=3, include_bias=False),
                          LR(penalty="l2", C=0.5, max_iter=2000, class_weight=cw))
        scale = True
    else:
        raise ValueError(name)

    def fit_fn(Xtr, ytr, groups=None):
        Xtr = np.asarray(Xtr, float)
        if scale:
            sc = StandardScaler().fit(Xtr)
            m.fit(sc.transform(Xtr), np.asarray(ytr, int))

            def pred(Xte, groups_te=None):
                return m.predict_proba(sc.transform(np.asarray(Xte, float)))[:, 1]
        else:
            m.fit(Xtr, np.asarray(ytr, int))

            def pred(Xte, groups_te=None):
                return m.predict_proba(np.asarray(Xte, float))[:, 1]
        return pred
    return fit_fn, False


def make_firth():
    def fit_fn(Xtr, ytr, groups=None):
        Xtr = np.asarray(Xtr, float)
        mu, sd = Xtr.mean(0), Xtr.std(0)
        sd[sd == 0] = 1.0
        Xs = (Xtr - mu) / sd
        beta, conv = firth_logistic_fit(Xs, np.asarray(ytr, int))

        def pred(Xte, groups_te=None):
            return firth_predict(beta, (np.asarray(Xte, float) - mu) / sd)
        return pred
    return fit_fn, False


def make_glmm():
    def fit_fn(Xtr, ytr, groups=None):
        m = GLMMPQL().fit(np.asarray(Xtr, float), np.asarray(ytr, int),
                          np.asarray(groups))
        return lambda Xte, g_te=None: m.predict(Xte, g_te)
    return fit_fn, True


MODELS = {"ridge": make_model, "lasso": make_model, "elasticnet": make_model,
          "firth": make_firth, "glmm_pql": make_glmm,
          "rf": make_model, "gbm": make_model, "mlp": make_model, "gam": make_model}


# ---------------------------------------------------------------- feature sets
def build_features(df, feats):
    """df: census-like DataFrame; feats: list of column names / transform specs.
    Specs: 'name' plain, 'log1p:name', 'sq:name', 'int:a*b'."""
    cols = []
    for f in feats:
        if f.startswith("log1p:"):
            v = np.log1p(np.clip(df[f[6:]].values, 0, None))
        elif f.startswith("sq:"):
            v = df[f[3:]].values ** 2
        elif f.startswith("int:"):
            a, b = f[4:].split("*")
            v = df[a].values * df[b].values
        else:
            v = df[f].values
        cols.append(v)
    return np.column_stack(cols)


FEAT_SETS = {
    "A_orig3": CORE3,
    "B_plusCAI": CORE3 + ["CAI"],
    "C_extended": CORE3 + ["CAI", "n_window_peaks", "gene_len", "acc_tot",
                           "int:acc_sparsity*ga_sd", "int:acc_sparsity*focal_share_raw",
                           "int:ga_sd*focal_share_raw", "int:ga_sd*CAI",
                           "int:focal_share_raw*CAI", "int:acc_sparsity*CAI",
                           "sq:acc_sparsity", "sq:ga_sd", "sq:focal_share_raw",
                           "log1p:CAI", "log1p:ga_sd"],
}


def add_derived_columns(df, D):
    """attach n_window_peaks, gene_len, acc_tot to a census-like frame (in place-ish)."""
    _, cnts = D.window_peak_lists()
    gw = D.gene_windows.set_index("gene")
    gene_len = (gw["end"] - gw["start"]).values  # window span incl +/-2kb
    w_map = pd.Series(np.arange(len(D.win_names)), index=D.win_names)
    widx = w_map.loc[df["gene"].values].values
    df = df.copy()
    df["n_window_peaks"] = cnts[widx]
    df["gene_len"] = gene_len[widx]
    # acc_tot: condition-mean window raw count per donor
    cond_codes = pd.Categorical(df["condition"], categories=COND_ORDER).codes
    win_raw = D.mat("win_raw")
    dm = D.donor_meta
    cond_donors = [np.where(dm["condition"].values == c)[0] for c in COND_ORDER]
    acc_tot = np.zeros(len(df))
    for ci in range(4):
        m = cond_codes == ci
        sub = win_raw[np.ix_(widx[m], cond_donors[ci])]
        acc_tot[m] = sub.mean(axis=1)
    df["acc_tot"] = acc_tot
    return df
