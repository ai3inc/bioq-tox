"""Evaluation by novelty band with cluster-bootstrap confidence intervals. NumPy + scikit-learn only.

Everything that is reported on a test set goes through `band_table`: one row per (arm, band) with n, positives, AUROC, AUPRC (and the prevalence, which is
the AUPRC of a random score) and, at fixed thresholds, recall and the realised false-positive rate. Intervals are 95% percentile intervals of a bootstrap
that resamples whole 30%-identity CLUSTERS inside the band (near-identical members of one family are not independent test points).
The same resamples are used for every arm, so differences between arms are paired.
"""
from __future__ import annotations

import numpy as np
from scipy.stats import rankdata
from sklearn.metrics import average_precision_score

from .homology import BAND_EDGES, BAND_NAMES, band_index


def auroc(y, s) -> float:
    y = np.asarray(y, int)
    n1 = int(y.sum()); n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return float("nan")
    r = rankdata(s)
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2.0) / (n1 * n0))


def auprc(y, s) -> float:
    y = np.asarray(y, int)
    return float(average_precision_score(y, s)) if 0 < y.sum() < len(y) else float("nan")


def recall_fpr(y, s, thr):
    """(recall, false-positive rate) of the call `s >= thr`."""
    y = np.asarray(y, int); s = np.asarray(s)
    hit = s >= thr
    p, n = (y == 1), (y == 0)
    return (float(hit[p].mean()) if p.any() else float("nan")), (float(hit[n].mean()) if n.any() else float("nan"))


def threshold_at_fpr(neg_scores, fpr: float) -> float:
    """The smallest threshold whose false-positive rate on `neg_scores` is at most `fpr` (calls are `score >= thr`)."""
    s = np.sort(np.asarray(neg_scores))
    k = int(np.floor(fpr * len(s)))
    return float(np.nextafter(s[-k - 1], np.inf)) if k < len(s) else float(s[0])


class Bootstrap:
    """Cluster bootstrap draws for one subset: `idx[b]` are the row indices of resample b."""

    def __init__(self, clusters, B: int = 2000, seed: int = 20261201):
        clusters = np.asarray(clusters)
        uniq, inv = np.unique(clusters, return_inverse=True)
        members = [np.flatnonzero(inv == k) for k in range(len(uniq))]
        rng = np.random.default_rng(seed)
        self.idx = [np.concatenate([members[k] for k in rng.integers(0, len(uniq), len(uniq))]) for _ in range(B)]
        self.n_clusters = len(uniq)

    def ci(self, fn, *arrays, level=0.95):
        vals = []
        for ix in self.idx:
            v = fn(*[a[ix] for a in arrays])
            if v == v:
                vals.append(v)
        if len(vals) < 20:
            return (float("nan"), float("nan"))
        a = (1 - level) / 2
        lo, hi = np.quantile(vals, [a, 1 - a])
        return (float(lo), float(hi))


def band_of_ident(ident) -> np.ndarray:
    return np.array([band_index(x) for x in ident])


MIN_N = 10


def band_table(y, scores: dict, ident, clusters, thresholds: dict | None = None, B: int = 2000, reference: str | None = None, seed: int = 20261201):
    """y: labels; scores: arm -> score array; ident: ident_q to the nearest training sequence; clusters: 30% cluster id per row.
    thresholds: arm -> {"fpr1": thr, "fpr5": thr} (chosen on the validation negatives). reference: arm for the paired AUROC difference.
    Returns {band name or 'all': {"n", "positives", "negatives", "prevalence", "interval_claim": bool, arm: {...}}}."""
    y = np.asarray(y, int); ident = np.asarray(ident, float); clusters = np.asarray(clusters)
    bands = band_of_ident(ident)
    out = {}
    subsets = [("all", np.ones(len(y), bool))] + [(BAND_NAMES[b], bands == b) for b in range(len(BAND_NAMES))]
    for name, m in subsets:
        ys = y[m]
        row = {"n": int(m.sum()), "positives": int(ys.sum()), "negatives": int((1 - ys).sum()),
               "prevalence": float(ys.mean()) if m.any() else float("nan")}
        row["interval_claim"] = bool(row["positives"] >= MIN_N and row["negatives"] >= MIN_N)
        boot = Bootstrap(clusters[m], B, seed) if row["interval_claim"] else None
        ref = None
        for arm, s in scores.items():
            ss = np.asarray(s, float)[m]
            r = {"auroc": auroc(ys, ss), "auprc": auprc(ys, ss)}
            if boot is not None:
                r["auroc_ci"] = boot.ci(auroc, ys, ss)
                r["auprc_ci"] = boot.ci(auprc, ys, ss)
            for key, thr in (thresholds or {}).get(arm, {}).items():
                rec, fp = recall_fpr(ys, ss, thr)
                r[f"recall_{key}"], r[f"fpr_{key}"] = rec, fp
                if boot is not None:
                    r[f"recall_{key}_ci"] = boot.ci(lambda a, b, t=thr: recall_fpr(a, b, t)[0], ys, ss)
            row[arm] = r
        if boot is not None and reference in scores:
            sref = np.asarray(scores[reference], float)[m]
            for arm, s in scores.items():
                if arm == reference:
                    continue
                ss = np.asarray(s, float)[m]
                d = auroc(ys, ss) - auroc(ys, sref)
                lo, hi = boot.ci(lambda a, b, c: auroc(a, b) - auroc(a, c), ys, ss, sref)
                row[arm]["auroc_minus_" + reference] = {"diff": d, "ci": (lo, hi), "excludes_zero": bool(lo > 0 or hi < 0)}
        out[name] = row
    return out


class ECDF:
    """Empirical CDF of a reference sample with mid-rank ties; a plain object so that it can be pickled."""

    def __init__(self, reference_scores):
        self.ref = np.sort(np.asarray(reference_scores, float))

    def __call__(self, v):
        v = np.asarray(v, float)
        lo = np.searchsorted(self.ref, v, side="left"); hi = np.searchsorted(self.ref, v, side="right")
        return (lo + hi) / (2.0 * len(self.ref))


def ecdf_map(reference_scores):
    return ECDF(reference_scores)


def knots_of(reference_scores, k: int = 2001):
    """A compact, serialisable ECDF: quantiles of the reference sample. `apply_knots` interpolates them."""
    return np.quantile(np.asarray(reference_scores, float), np.linspace(0.0, 1.0, k))


def apply_knots(knots, v):
    knots = np.asarray(knots, float)
    # ties at the ends (many exact zeros) must not jump: searchsorted on the sorted knots gives the mid-rank of the plateau
    lo = np.searchsorted(knots, v, side="left"); hi = np.searchsorted(knots, v, side="right")
    inner = np.interp(v, knots, np.linspace(0.0, 1.0, len(knots)))
    plateau = hi - lo > 1
    mid = (lo + hi - 1) / (2.0 * (len(knots) - 1))
    return np.where(plateau, mid, inner)
