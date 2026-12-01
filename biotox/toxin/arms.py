"""The scoring arms, candidates and baselines, as small functions over a common `Table` of rows.

A Table holds, for a list of rows (dicts from `data.read_dataset` plus cluster/fold), the arrays every arm needs: labels, ESM-2 embeddings,
lengths, sequences, lineage strings and the MMseqs2 best hits to the training set.
"""
from __future__ import annotations

import numpy as np

from ..features import comp_feat
from ..heads import FlatForest, LogisticHead, flatten_forests
from . import homology as H

AA = "ACDEFGHIKLMNPQRSTVWY"
SEEDS = (20261127, 11, 23, 37, 41)
LR_GRID = (0.001, 0.01, 0.1)
W_GRID = (0.25, 0.5, 0.75)


class Table:
    def __init__(self, rows, emb_index, E, best):
        self.rows = rows
        self.y = np.array([r["label"] for r in rows], int)
        self.acc = [r["accession"] for r in rows]
        self.seqs = [r["seq"] for r in rows]
        self.length = np.array([r["length"] for r in rows], float)
        self.lineage = [r["lineage_names"] for r in rows]
        self.cluster = np.array([r["cluster"] for r in rows])
        self.X = E[[emb_index[a] for a in self.acc]] if E is not None else None
        self.best = [best.get(a) for a in self.acc] if best is not None else None

    def ident(self):
        """ident_q to the nearest training sequence of either label (0 for no hit)."""
        return np.array([(b["any"]["ident_q"] if b and b["any"] else 0.0) for b in self.best])

    def h_score(self):
        return np.array([(b["toxin"]["ident_q"] if b and b["toxin"] else 0.0) for b in self.best])

    def nn_score(self):
        return np.array([((b["toxin"]["ident_q"] if b["toxin"] else 0.0) - (b["nontoxin"]["ident_q"] if b["nontoxin"] else 0.0)) for b in self.best])


def aac(seqs):
    X = np.zeros((len(seqs), 20), np.float32)
    for i, s in enumerate(seqs):
        for j, c in enumerate(AA):
            X[i, j] = s.count(c)
        X[i] /= max(len(s), 1)
    return X


def dpc(seqs):
    idx = {c: i for i, c in enumerate(AA)}
    X = np.zeros((len(seqs), 400), np.float32)
    for i, s in enumerate(seqs):
        for a, b in zip(s, s[1:]):
            X[i, idx[a] * 20 + idx[b]] += 1
        X[i] /= max(len(s) - 1, 1)
    return X


def length_feats(length):
    L = np.log(np.asarray(length, float))
    return np.c_[L, L * L]


def comp_rf_feats(t: Table):
    return np.c_[aac(t.seqs), dpc(t.seqs), np.log(t.length)]


def _split_names(s):
    return s.split(";")


def tax_matrix(lineages, vec=None):
    from sklearn.feature_extraction.text import CountVectorizer
    if vec is None:
        vec = CountVectorizer(binary=True, lowercase=False, tokenizer=_split_names, token_pattern=None).fit(lineages)
    return vec, vec.transform(lineages)


def fit_baselines(t: Table, log=print) -> dict:
    """Length, composition, composition forest, taxonomy, taxonomy+length. Fitted on the training table only."""
    from scipy.sparse import csr_matrix, hstack
    from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    m = {}
    m["length"] = HistGradientBoostingClassifier(max_iter=100, class_weight="balanced", random_state=1).fit(t.length[:, None], t.y)
    m["comp_lr"] = LogisticHead.fit(comp_feat(t.seqs), t.y, C=0.1)
    log("fit comp rf")
    m["comp_rf"] = RandomForestClassifier(n_estimators=500, min_samples_leaf=3, class_weight="balanced", random_state=1, n_jobs=-1).fit(comp_rf_feats(t), t.y)
    vec, T = tax_matrix(t.lineage)
    m["tax_vec"] = vec
    m["tax_lr"] = LogisticRegression(C=1.0, class_weight="balanced", max_iter=3000).fit(T, t.y)
    sc = StandardScaler().fit(length_feats(t.length))
    m["len_scaler"] = sc
    m["tax_len_lr"] = LogisticRegression(C=1.0, class_weight="balanced", max_iter=3000).fit(hstack([T, csr_matrix(sc.transform(length_feats(t.length)))]).tocsr(), t.y)
    return m


def score_baselines(m: dict, t: Table) -> dict:
    from scipy.sparse import csr_matrix, hstack
    _, T = tax_matrix(t.lineage, m["tax_vec"])
    return {"length": m["length"].predict_proba(t.length[:, None])[:, 1],
            "composition": m["comp_lr"].score(comp_feat(t.seqs)),
            "composition_forest": m["comp_rf"].predict_proba(comp_rf_feats(t))[:, 1],
            "taxonomy": m["tax_lr"].decision_function(T),
            "taxonomy_length": m["tax_len_lr"].decision_function(hstack([T, csr_matrix(m["len_scaler"].transform(length_feats(t.length)))]).tocsr())}


def fit_learned(t: Table, log=print, lr_grid=LR_GRID, seeds=SEEDS, trees=500, leaf=3, with_rf=True) -> dict:
    from sklearn.ensemble import RandomForestClassifier
    m = {}
    for C in lr_grid:
        log(f"fit LR C={C}")
        m[f"lr_{C}"] = LogisticHead.fit(t.X, t.y, C=C)
    if with_rf:
        forests = []
        for sd in seeds:
            log(f"fit RF seed {sd}")
            forests.append(RandomForestClassifier(n_estimators=trees, min_samples_leaf=leaf, class_weight="balanced", random_state=sd, n_jobs=-1).fit(t.X, t.y))
        m["rf"] = FlatForest(flatten_forests(forests))      # the artifact that is exported is the one that is evaluated
    return m


def score_learned(m: dict, t: Table) -> dict:
    out = {}
    for k, v in m.items():
        if k.startswith("lr_"):
            out[k] = v.score(t.X)
        elif k == "rf":
            out["rf"] = v.score(t.X)
    return out


def mahalanobis_fit(X):
    from sklearn.covariance import LedoitWolf
    lw = LedoitWolf().fit(X)
    return lw.location_.astype(np.float64), lw.precision_.astype(np.float64)


def mahalanobis(X, mu, P):
    d = np.asarray(X, np.float64) - mu
    return np.sqrt(np.maximum((d @ P * d).sum(1), 0.0))


def group_balanced_weights(t: Table):
    """Sample weights that give the two classes the same taxon-group composition: the negatives of a group weigh as much, in total, as its positives.
    Groups with only one class keep their positives and lose their negatives. Used for the `LR_group_balanced` arm (post-hoc)."""
    groups = np.array([r["group"] for r in t.rows])
    w = np.ones(len(t.y))
    for g in set(groups):
        m = groups == g
        p, n = int((t.y[m] == 1).sum()), int((t.y[m] == 0).sum())
        if p and n:
            w[m & (t.y == 0)] = p / n
        elif n:
            w[m] = 0.0
    return w
