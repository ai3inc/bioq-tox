"""Inference for the stox_own weights: logistic regression and random forest are pure NumPy arrays, LightGBM is a text model file. No pickle anywhere."""
from __future__ import annotations

import hashlib
import json
import os

import numpy as np

from . import chem

LOGIT_EPS = 1e-4


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def logit(p):
    p = np.clip(np.asarray(p, dtype=np.float64), LOGIT_EPS, 1 - LOGIT_EPS)
    return np.log(p / (1 - p))


def sigmoid(z):
    return 1.0 / (1.0 + np.exp(-np.clip(z, -30, 30)))


# ---- feature matrices ---------------------------------------------------------------------------------------------
def desc_stats(D: np.ndarray):
    med = np.nanmedian(D, axis=0)
    med = np.where(np.isfinite(med), med, 0.0)
    q1, q3 = np.nanpercentile(D, 25, axis=0), np.nanpercentile(D, 75, axis=0)
    iqr = np.where(np.isfinite(q3 - q1) & ((q3 - q1) > 1e-9), q3 - q1, 1.0)
    return med, iqr


def matrix(kind: str, C: np.ndarray, D: np.ndarray, med: np.ndarray, iqr: np.ndarray) -> np.ndarray:
    Dn = np.where(np.isfinite(D), D, med[None, :])
    if kind == "lr":
        Z = np.clip((Dn - med[None, :]) / iqr[None, :], -5, 5)
        return np.hstack([np.log1p(C), Z]).astype(np.float32)
    return np.hstack([C, Dn]).astype(np.float32)           # trees: raw counts and imputed descriptors


# ---- numpy predictors ---------------------------------------------------------------------------------------------
def lr_predict(X, coef, intercept):
    return sigmoid(X.astype(np.float64) @ coef + intercept)


def forest_from_sklearn(rf):
    feat, thr, left, right, val, roots = [], [], [], [], [], []
    off = 0
    for est in rf.estimators_:
        t = est.tree_
        n = t.node_count
        v = t.value[:, 0, :]
        p = v[:, 1] / np.maximum(v.sum(axis=1), 1e-12)
        roots.append(off)
        feat.append(t.feature.astype(np.int32))
        thr.append(t.threshold.astype(np.float64))
        left.append(np.where(t.children_left >= 0, t.children_left + off, -1).astype(np.int32))
        right.append(np.where(t.children_right >= 0, t.children_right + off, -1).astype(np.int32))
        val.append(p.astype(np.float32))
        off += n
    return {"feat": np.concatenate(feat), "thr": np.concatenate(thr), "left": np.concatenate(left), "right": np.concatenate(right),
            "val": np.concatenate(val), "roots": np.asarray(roots, dtype=np.int64)}


def forest_predict(X, a):
    X = np.asarray(X, dtype=np.float32)
    n = len(X)
    acc = np.zeros(n, dtype=np.float64)
    rows = np.arange(n)
    for r in a["roots"]:
        node = np.full(n, r, dtype=np.int64)
        while True:
            f = a["feat"][node]
            leaf = a["left"][node] < 0
            if leaf.all():
                break
            fv = X[rows, np.where(leaf, 0, f)]
            go_left = fv <= a["thr"][node]
            nxt = np.where(go_left, a["left"][node], a["right"][node])
            node = np.where(leaf, node, nxt)
        acc += a["val"][node]
    return acc / len(a["roots"])


# ---- bundle -------------------------------------------------------------------------------------------------------
class Bundle:
    """One endpoint: meta.json + arrays.npz (+ model.txt for LightGBM). Hashes are checked on load."""

    def __init__(self, directory: str, check: bool = True):
        self.dir = directory
        self.meta = json.load(open(os.path.join(directory, "meta.json")))
        m = self.meta
        if check:
            for name, want in m["files"].items():
                got = sha256_file(os.path.join(directory, name))
                if got != want:
                    raise ValueError("sha256 mismatch for " + name)
        z = np.load(os.path.join(directory, "arrays.npz"), allow_pickle=False)
        self.a = {k: z[k] for k in z.files}
        self.family = m["family"]
        self.names = m["descriptor_names"]
        self.med, self.iqr = self.a["desc_median"], self.a["desc_iqr"]
        self.train_bits = self.a["train_bits_packed"]
        self.booster = None
        if self.family == "lgbm":
            import lightgbm as lgb
            self.booster = lgb.Booster(model_file=os.path.join(directory, "model.txt"))
        self.platt = (float(m["platt"]["a"]), float(m["platt"]["b"]))

    def raw(self, C, D):
        X = matrix("lr" if self.family == "lr" else "tree", C, D, self.med, self.iqr)
        if self.family == "lr":
            return lr_predict(X, self.a["coef"], float(self.a["intercept"][0]))
        if self.family == "rf":
            return forest_predict(X, {k: self.a["rf_" + k] for k in ("feat", "thr", "left", "right", "val", "roots")})
        return np.asarray(self.booster.predict(X.astype(np.float64)))

    def calibrate(self, raw):
        return sigmoid(self.platt[0] * logit(raw) + self.platt[1])

    def max_tanimoto(self, bits_q: np.ndarray) -> float:
        q = chem.pack(bits_q[None, :])[0]
        return float(chem.tanimoto_to(q, self.train_bits).max())

    def nearest_in_train(self, bits_q, k=1):
        q = chem.pack(bits_q[None, :])[0]
        s = chem.tanimoto_to(q, self.train_bits)
        return np.sort(s)[::-1][:k]
