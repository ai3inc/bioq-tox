"""Metrics and cluster bootstrap for the by-novelty evaluation. Pure NumPy (AUROC and Spearman come from eval.bands)."""
from __future__ import annotations

import numpy as np

from .bands import _rank, auroc, spearman


def average_precision(y, s) -> float:
    """Area under the precision-recall curve as the mean of the precision at each positive (ties broken pessimistically
    by processing equal scores together)."""
    y = np.asarray(y, int)
    s = np.asarray(s, float)
    if y.sum() == 0:
        return float("nan")
    order = np.argsort(-s, kind="mergesort")
    y, s = y[order], s[order]
    tp = np.cumsum(y)
    fp = np.cumsum(1 - y)
    last = np.r_[s[1:] != s[:-1], True]          # the last index of each group of tied scores
    tp, fp = tp[last], fp[last]
    prec = tp / (tp + fp)
    rec = tp / y.sum()
    return float(np.sum(np.diff(np.r_[0.0, rec]) * prec))


def _groups(group_ids):
    g = np.asarray(group_ids)
    u = np.unique(g)
    return [np.where(g == k)[0] for k in u]


def cluster_bootstrap(stat, arrays, group_ids, n_boot: int = 2000, seed: int = 20261201, alpha: float = 0.05):
    """Resample whole groups with replacement (a group drawn twice counts twice: the textbook bootstrap).
    `stat(*arrays_subset)` returns a float (nan allowed: dropped). Returns (point, lo, hi, n_valid_draws)."""
    arrays = [np.asarray(a) for a in arrays]
    point = stat(*arrays)
    members = _groups(group_ids)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n_boot):
        take = rng.integers(0, len(members), len(members))
        idx = np.concatenate([members[t] for t in take])
        v = stat(*[a[idx] for a in arrays])
        if v == v:
            vals.append(v)
    if len(vals) < 20:
        return point, float("nan"), float("nan"), len(vals)
    lo, hi = np.quantile(vals, [alpha / 2, 1 - alpha / 2])
    return float(point), float(lo), float(hi), len(vals)


def paired_bootstrap(stat_a, stat_b, arrays, group_ids, n_boot: int = 2000, seed: int = 20261201, alpha: float = 0.05):
    """Same resamples for two statistics; returns the difference stat_a - stat_b as (point, lo, hi)."""
    arrays = [np.asarray(a) for a in arrays]
    point = stat_a(*arrays) - stat_b(*arrays)
    members = _groups(group_ids)
    rng = np.random.default_rng(seed)
    vals = []
    for _ in range(n_boot):
        take = rng.integers(0, len(members), len(members))
        idx = np.concatenate([members[t] for t in take])
        sub = [a[idx] for a in arrays]
        v = stat_a(*sub) - stat_b(*sub)
        if v == v:
            vals.append(v)
    if len(vals) < 20:
        return float(point), float("nan"), float("nan")
    lo, hi = np.quantile(vals, [alpha / 2, 1 - alpha / 2])
    return float(point), float(lo), float(hi)


__all__ = ["average_precision", "cluster_bootstrap", "paired_bootstrap", "auroc", "spearman", "_rank"]
