"""Probe sequences for the out-of-domain and false-positive behaviour. None is derived from a toxin.

  uniform_random   residues drawn uniformly from the 20 amino acids
  shuffled         composition-preserving shuffles of NON-toxin proteins
  heptad           synthetic helical heptad-repeat sequences (hydrophobic a/d, charged e/g): a stand-in for designed-like inputs, not real designs
"""
from __future__ import annotations

import numpy as np

AA = "ACDEFGHIKLMNPQRSTVWY"


def uniform_random(n, lengths, rng):
    return ["".join(rng.choice(list(AA), int(L))) for L in rng.choice(lengths, n)]


def shuffled(seqs, rng):
    out = []
    for s in seqs:
        c = list(s); rng.shuffle(c); out.append("".join(c))
    return out


def heptad(n, rng, lo=60, hi=200):
    out = []
    for _ in range(n):
        L = int(rng.integers(lo, hi + 1)); s = []
        while len(s) < L:
            for pos in "abcdefg":
                pool = {"a": "LIV", "d": "LIV", "e": "EKR", "g": "EKQ"}.get(pos, "AEKQSR")
                s.append(pool[int(rng.integers(len(pool)))])
        out.append("".join(s[:L]))
    return out


def make(background_rows, n=300, seed=11):
    rng = np.random.default_rng(seed)
    lengths = [r["length"] for r in background_rows]
    pick = [background_rows[i] for i in rng.choice(len(background_rows), n, replace=False)]
    return {"uniform_random": uniform_random(n, lengths, rng), "shuffled": shuffled([r["seq"] for r in pick], rng), "heptad": heptad(n, rng)}
