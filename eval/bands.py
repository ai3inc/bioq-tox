"""Score a model by how new each test peptide is. Pure NumPy.

A model is only as good as the sequences it has not seen, and a pooled number hides that. This groups test peptides by
their identity to the nearest TRAINING peptide, then reports a rank statistic per group.

identity(a, b) = 2 * (longest common contiguous block) / (len(a) + len(b)), on the first 120 residues. It is a strict
lower bound of an alignment identity and cheap enough to run against a few thousand training sequences; candidates come
from a 4-mer index (a training peptide is compared only when it shares at least 30% of the test peptide's 4-mers).

    python -m eval.bands --train train.tsv --test test.tsv --column log10_hc50 --expect negative
"""
from __future__ import annotations

import argparse
import csv
from difflib import SequenceMatcher

import numpy as np

K = 4


def identity(a: str, b: str) -> float:
    a, b = a[:120], b[:120]
    m = SequenceMatcher(None, a, b, autojunk=False).find_longest_match(0, len(a), 0, len(b))
    return 2.0 * m.size / (len(a) + len(b))


def kmers(s):
    return {s[i:i + K] for i in range(len(s) - K + 1)}


def build_index(seqs):
    idx = {}
    for s in seqs:
        for k in kmers(s):
            idx.setdefault(k, []).append(s)
    return idx


def best_identity(s, idx):
    ks = kmers(s)
    if not ks:
        return 0.0
    need = 0.30 * max(1, len(ks))
    cnt = {}
    for k in ks:
        for t in idx.get(k, ()):
            cnt[t] = cnt.get(t, 0) + 1
    return max((identity(s, t) for t, c in cnt.items() if c >= need), default=0.0)


def band_of(v, edges=(0.60, 0.99)):
    """0: new (< 0.60), 1: related (0.60 to < 0.99), 2: in the training set (>= 0.99)."""
    return int(sum(v >= e for e in edges))


def _rank(x):
    x = np.asarray(x, float)
    order = np.argsort(x, kind="mergesort")
    r = np.empty(len(x)); r[order] = np.arange(1, len(x) + 1)
    for v in np.unique(x):
        m = x == v
        if m.sum() > 1:
            r[m] = r[m].mean()
    return r


def spearman(a, b):
    ra, rb = _rank(a), _rank(b)
    ra, rb = ra - ra.mean(), rb - rb.mean()
    d = np.sqrt((ra ** 2).sum() * (rb ** 2).sum())
    return float((ra * rb).sum() / d) if d else float("nan")


def auroc(y, s):
    y = np.asarray(y, int); r = _rank(s)
    n1 = int((y == 1).sum()); n0 = len(y) - n1
    return float((r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)) if n1 and n0 else float("nan")


def band_report(train_seqs, test_seqs, scores, truth, binary=False, edges=(0.60, 0.99)):
    """Per band: n, and AUROC (binary truth) or |Spearman| (continuous truth, sign ignored: a model that ranks backwards
    on a continuous scale is as informative as one that ranks forwards, and the sign is checked separately)."""
    idx = build_index(train_seqs)
    ids = np.array([best_identity(s, idx) for s in test_seqs])
    bands = np.array([band_of(v, edges) for v in ids])
    names = ["new (<%.2f)" % edges[0], "related (%.2f-%.2f)" % edges, "in training (>=%.2f)" % edges[1]]
    out = {}
    for b, nm in enumerate(names):
        m = bands == b
        if m.sum() < 3:
            out[nm] = {"n": int(m.sum()), "stat": None}
            continue
        out[nm] = {"n": int(m.sum()), "stat": auroc(np.asarray(truth)[m], np.asarray(scores)[m]) if binary
                   else abs(spearman(np.asarray(truth, float)[m], np.asarray(scores, float)[m]))}
    out["all"] = {"n": len(test_seqs), "stat": auroc(truth, scores) if binary else abs(spearman(truth, scores))}
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--train", required=True); ap.add_argument("--test", required=True)
    ap.add_argument("--scores-col", default="score"); ap.add_argument("--column", default="label")
    ap.add_argument("--binary", action="store_true")
    a = ap.parse_args()
    tr = [r["seq"].strip().upper() for r in csv.DictReader(open(a.train), delimiter="\t")]
    rows = list(csv.DictReader(open(a.test), delimiter="\t"))
    rep = band_report(tr, [r["seq"].strip().upper() for r in rows], [float(r[a.scores_col]) for r in rows],
                      [float(r[a.column]) for r in rows], a.binary)
    for k, v in rep.items():
        print(f"{k:24s} n={v['n']:5d}  {'-' if v['stat'] is None else format(v['stat'], '.3f')}")


if __name__ == "__main__":
    main()
