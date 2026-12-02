"""Evaluation by novelty: Butina clusters, grouped repeated folds, max-Tanimoto bands, trivial baselines, cluster bootstrap, calibration.
Pure NumPy / scikit-learn / LightGBM. Nothing here looks at held-out labels to choose anything."""
from __future__ import annotations

import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, matthews_corrcoef
from sklearn.model_selection import StratifiedGroupKFold

from . import chem
from . import predict as P

BAND_EDGES = (0.4, 0.6, 0.8)
BAND_NAMES = ("<0.4", "0.4-0.6", "0.6-0.8", ">=0.8")
PHYSCHEM12 = ["MolWt", "MolLogP", "TPSA", "NumHDonors", "NumHAcceptors", "NumRotatableBonds", "RingCount", "NumAromaticRings",
              "FractionCSP3", "HeavyAtomCount", "NumHeteroatoms", "MolMR"]


# ---- clustering and folds -----------------------------------------------------------------------------------------
def butina(bits: np.ndarray, sim_cut: float = 0.6) -> np.ndarray:
    S = chem.tanimoto_matrix(bits, bits)
    nb = [np.flatnonzero(S[i] >= sim_cut) for i in range(len(S))]
    order = np.argsort([-len(x) for x in nb], kind="stable")
    cl = np.full(len(S), -1, dtype=np.int64)
    k = 0
    for i in order:
        if cl[i] >= 0:
            continue
        members = [j for j in nb[i] if cl[j] < 0]
        cl[members] = k
        cl[i] = k
        k += 1
    return cl


def folds(y, groups, seed, n_splits=5):
    return list(StratifiedGroupKFold(n_splits=n_splits, shuffle=True, random_state=seed).split(np.zeros(len(y)), y, groups))


# ---- metrics ------------------------------------------------------------------------------------------------------
def _rank(x):
    x = np.asarray(x, float)
    u, inv, cnt = np.unique(x, return_inverse=True, return_counts=True)
    return (np.cumsum(cnt) - (cnt - 1) / 2.0)[inv]


def auroc(y, s):
    y = np.asarray(y, int)
    n1 = int((y == 1).sum()); n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return float("nan")
    r = _rank(s)
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def prevalence_matched_calls(score, prevalence):
    """Positive call for the top `prevalence` share of the scores (ties broken by rank)."""
    k = int(round(prevalence * len(score)))
    out = np.zeros(len(score), dtype=int)
    if k > 0:
        out[np.argsort(-np.asarray(score), kind="stable")[:k]] = 1
    return out


def metrics(y, s, prevalence):
    y = np.asarray(y, int)
    res = {"n": int(len(y)), "pos": int(y.sum())}
    if len(y) == 0 or y.sum() == 0 or y.sum() == len(y):
        res.update(auroc=float("nan"), auprc=float("nan"), mcc=float("nan"), bacc=float("nan"))
        return res
    c = prevalence_matched_calls(s, prevalence)
    tp = ((c == 1) & (y == 1)).sum(); tn = ((c == 0) & (y == 0)).sum()
    res.update(auroc=auroc(y, s), auprc=float(average_precision_score(y, s)), mcc=float(matthews_corrcoef(y, c)),
               bacc=float(0.5 * (tp / y.sum() + tn / (len(y) - y.sum()))))
    return res


def band_index(maxsim):
    return np.digitize(maxsim, BAND_EDGES)          # 0: <0.4, 1: 0.4-0.6, 2: 0.6-0.8, 3: >=0.8


# ---- models -------------------------------------------------------------------------------------------------------
def fit_family(fam, Ctr, Dtr, ytr, seed=0):
    """-> predictor object with .predict(C, D)->prob and export arrays. fam in lr_0.01, lr_0.1, lr_1, lgbm, rf."""
    med, iqr = P.desc_stats(Dtr)
    if fam.startswith("lr"):
        C = float(fam.split("_")[1])
        X = P.matrix("lr", Ctr, Dtr, med, iqr)
        m = LogisticRegression(C=C, solver="lbfgs", max_iter=400, class_weight="balanced").fit(X, ytr)
        return {"fam": "lr", "name": fam, "med": med, "iqr": iqr, "coef": m.coef_[0].astype(np.float64), "intercept": m.intercept_.astype(np.float64)}
    X = P.matrix("tree", Ctr, Dtr, med, iqr)
    if fam == "lgbm":
        import lightgbm as lgb
        m = lgb.LGBMClassifier(n_estimators=200, learning_rate=0.08, num_leaves=15, min_child_samples=5, subsample=0.8, subsample_freq=1,
                               colsample_bytree=0.25, reg_lambda=1.0, n_jobs=1, verbose=-1, random_state=seed, force_row_wise=True).fit(X, ytr)
        return {"fam": "lgbm", "name": fam, "med": med, "iqr": iqr, "model": m}
    if fam == "rf":
        m = RandomForestClassifier(n_estimators=150, min_samples_leaf=2, max_features="sqrt", n_jobs=1, class_weight="balanced_subsample", random_state=seed).fit(X, ytr)
        return {"fam": "rf", "name": fam, "med": med, "iqr": iqr, "model": m, "arrays": None}
    raise ValueError(fam)


def predict_family(f, C, D):
    if f["fam"] == "lr":
        return P.lr_predict(P.matrix("lr", C, D, f["med"], f["iqr"]), f["coef"], float(f["intercept"][0]))
    X = P.matrix("tree", C, D, f["med"], f["iqr"])
    return f["model"].predict_proba(X)[:, 1]


FAMILIES = ["lr_0.01", "lr_0.1", "lr_1", "lgbm", "rf"]


def select_family(C, D, y, groups, seed):
    """Inner 3-fold (clusters kept together) on the training part only. -> (best family name, {family: inner AUROC})."""
    sc = {}
    fl = folds(y, groups, seed + 1000, n_splits=3)
    for fam in FAMILIES:
        oof = np.full(len(y), np.nan)
        for tr, te in fl:
            f = fit_family(fam, C[tr], D[tr], y[tr], seed)
            oof[te] = predict_family(f, C[te], D[te])
        sc[fam] = auroc(y, oof)
    best = max(sc, key=lambda k: (np.nan_to_num(sc[k], nan=0.0), -FAMILIES.index(k)))
    return best, sc


# ---- baselines ----------------------------------------------------------------------------------------------------
def baseline_scores(tr, te, y, bits, D, desc_names, alert_counts, S_te_tr=None):
    """All trivial baselines for one outer fold. Returns {name: scores for te}."""
    out = {}
    ytr = y[tr]
    # nearest-neighbour Tanimoto contrast
    S = S_te_tr if S_te_tr is not None else chem.tanimoto_matrix(bits[te], bits[tr])
    pos, neg = ytr == 1, ytr == 0
    out["nn"] = S[:, pos].max(axis=1) - S[:, neg].max(axis=1)
    # structural alerts (sign fixed on the training part)
    for nm, cnt in alert_counts.items():
        s_tr = cnt[tr]
        sign = 1.0 if (np.isnan(auroc(ytr, s_tr)) or auroc(ytr, s_tr) >= 0.5) else -1.0
        out[nm] = sign * cnt[te].astype(float)
    # molecular weight / logP only
    idx = [desc_names.index(n) for n in ("MolWt", "MolLogP")]
    X = D[:, idx]; med = np.nanmedian(X[tr], axis=0); sd = np.nanstd(X[tr], axis=0) + 1e-9
    Z = (np.where(np.isfinite(X), X, med) - med) / sd
    lr = LogisticRegression(C=1.0, max_iter=300, class_weight="balanced").fit(Z[tr], ytr)
    out["mw_logp"] = lr.predict_proba(Z[te])[:, 1]
    # physchem-12 small trees
    import lightgbm as lgb
    idx = [desc_names.index(n) for n in PHYSCHEM12]
    g = lgb.LGBMClassifier(n_estimators=100, learning_rate=0.05, num_leaves=4, min_child_samples=10, n_jobs=1, verbose=-1, random_state=0).fit(D[tr][:, idx], ytr)
    out["physchem12"] = g.predict_proba(D[te][:, idx])[:, 1]
    return out


# ---- bootstrap ----------------------------------------------------------------------------------------------------
def cluster_bootstrap(oof, y, groups, bandidx, names, best_baseline, B=1000, seed=0):
    """oof: {repeat: {name: scores}}; bandidx: {repeat: band index per compound}. Resamples clusters with replacement.
    -> dict with mean AUROC CIs of every name, of (model - best_baseline), and of the model inside each band."""
    rng = np.random.default_rng(seed)
    ug = np.unique(groups)
    members = {g: np.flatnonzero(groups == g) for g in ug}
    reps = sorted(oof)
    draws = {k: [] for k in names}
    diff, bands = [], {b: [] for b in range(4)}
    diff_each = {k: [] for k in names if k != "model"}
    for _ in range(B):
        pick = rng.choice(ug, size=len(ug), replace=True)
        idx = np.concatenate([members[g] for g in pick])
        yy = y[idx]
        row = {}
        for k in names:
            row[k] = np.nanmean([auroc(yy, oof[r][k][idx]) for r in reps])
            draws[k].append(row[k])
        diff.append(row["model"] - row[best_baseline])
        for k in diff_each:
            diff_each[k].append(row["model"] - row[k])
        for b in range(4):
            v = []
            for r in reps:
                m = bandidx[r][idx] == b
                v.append(auroc(yy[m], oof[r]["model"][idx][m]) if m.sum() > 5 else np.nan)
            bands[b].append(np.nanmean(v) if not np.all(np.isnan(v)) else np.nan)
    ci = lambda a: [float(np.nanpercentile(a, 2.5)), float(np.nanpercentile(a, 97.5))]
    return {"auroc_ci": {k: ci(draws[k]) for k in names}, "diff_vs_best_baseline": {"baseline": best_baseline, "ci": ci(diff), "mean": float(np.nanmean(diff))},
            "diff_vs_each_baseline": {k: {"mean": float(np.nanmean(v)), "ci": ci(v)} for k, v in diff_each.items()},
            "band_auroc_ci": {BAND_NAMES[b]: ci(bands[b]) if not np.all(np.isnan(bands[b])) else None for b in range(4)}}


# ---- calibration --------------------------------------------------------------------------------------------------
def platt_fit(raw, y):
    z = P.logit(raw).reshape(-1, 1)
    m = LogisticRegression(C=1e6, max_iter=500).fit(z, y)
    return float(m.coef_[0, 0]), float(m.intercept_[0])


def platt_apply(raw, ab):
    return P.sigmoid(ab[0] * P.logit(raw) + ab[1])


def crossfit_platt(raw, y, fold_list):
    """Calibrated held-out probabilities: for each fold, Platt is fitted on the held-out scores of the OTHER folds."""
    out = np.zeros(len(raw))
    for tr, te in fold_list:
        ab = platt_fit(raw[tr], y[tr])
        out[te] = platt_apply(raw[te], ab)
    return out


def reliability(p, y, bins=10):
    order = np.argsort(p)
    rows = []
    for ch in np.array_split(order, bins):
        if len(ch):
            rows.append({"n": int(len(ch)), "mean_p": float(p[ch].mean()), "observed": float(y[ch].mean())})
    return rows


def brier(p, y):
    return float(np.mean((p - y) ** 2))


def call_thresholds(p, y):
    """flag: at most 10% of known negatives at or above; clear: at most 10% of known positives at or below. -> (t_clear or None, t_flag)"""
    neg, pos = p[y == 0], p[y == 1]
    t_flag = float(np.quantile(neg, 0.90))
    t_clear = float(np.quantile(pos, 0.10))
    if t_clear >= t_flag:
        t_clear = None
    return t_clear, t_flag
