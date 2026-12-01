"""Sequence features. Pure NumPy, no model download.

`comp_feat` is the 26-dimensional composition vector the haemolysis head uses: the 20 amino-acid
frequencies, then length/100, the fraction of K+R, of D+E, of hydrophobic residues (AVILMFWY),
of C and of P. It must not change between training and scoring, so it lives in one place.
"""
import numpy as np

AAO = "ACDEFGHIKLMNPQRSTVWY"
_AA = frozenset(AAO)


def valid_sequence(s: str, lo: int = 5, hi: int = 200) -> bool:
    """Upper-case one-letter code, the 20 standard residues only, lo..hi long."""
    return isinstance(s, str) and lo <= len(s) <= hi and set(s) <= _AA


def comp_feat(seqs):
    X = np.zeros((len(seqs), len(AAO) + 6), np.float32)
    for i, s in enumerate(seqs):
        L = max(len(s), 1)
        for j, c in enumerate(AAO):
            X[i, j] = s.count(c) / L
        X[i, -6] = L / 100.0
        X[i, -5] = (s.count("K") + s.count("R")) / L
        X[i, -4] = (s.count("D") + s.count("E")) / L
        X[i, -3] = sum(c in "AVILMFWY" for c in s) / L
        X[i, -2] = s.count("C") / L
        X[i, -1] = s.count("P") / L
    return X
