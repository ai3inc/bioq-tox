"""Tiny NumPy-only helpers shared by training, evaluation and the service: empirical CDFs and their serialisable quantile knots."""
from __future__ import annotations

import numpy as np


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
