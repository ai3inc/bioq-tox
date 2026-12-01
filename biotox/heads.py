"""The two arms and the blend. Weights are stored as plain `.npz` arrays: no pickle, nothing that runs code when loaded.

  LogisticHead   standardised composition features -> a linear score
  FlatForest     a scikit-learn random forest flattened into arrays and evaluated with NumPy only
  quantile grids each arm's raw score is mapped through a stored quantile grid, so a sequence scores
                 the same alone or in a batch of a thousand; the blend is a weighted sum of the two
                 mapped scores (default 0.2 composition + 0.8 ESM forest).
"""
from __future__ import annotations

import numpy as np

KNOTS = 999


class LogisticHead:
    def __init__(self, mean, scale, coef, intercept):
        self.mean = np.asarray(mean, np.float64).ravel()
        self.scale = np.asarray(scale, np.float64).ravel()
        self.coef = np.asarray(coef, np.float64).ravel()
        self.intercept = float(np.asarray(intercept).ravel()[0])

    @classmethod
    def fit(cls, X, y, sample_weight=None, C=0.1):
        from sklearn.linear_model import LogisticRegression
        from sklearn.preprocessing import StandardScaler
        sc = StandardScaler().fit(X)
        lr = LogisticRegression(C=C, class_weight="balanced", max_iter=4000)
        lr.fit(sc.transform(X), y, sample_weight=sample_weight)
        return cls(sc.mean_, sc.scale_, lr.coef_, lr.intercept_)

    def score(self, X):
        return ((np.asarray(X, np.float64) - self.mean) / self.scale) @ self.coef + self.intercept

    def save(self, path):
        np.savez(path, mean=self.mean, scale=self.scale, coef=self.coef, intercept=np.array([self.intercept]))

    @classmethod
    def load(cls, path):
        z = np.load(path, allow_pickle=False)
        return cls(z["mean"], z["scale"], z["coef"], z["intercept"])


def flatten_forests(forests) -> dict:
    """Concatenate the trees of one or more fitted RandomForestClassifier into one table.
    Averaging all trees equals averaging the forests' predict_proba."""
    feats, thrs, lefts, rights, probs, offs = [], [], [], [], [], [0]
    for rf in forests:
        for est in rf.estimators_:
            t = est.tree_
            n = t.node_count
            feats.append(t.feature.astype(np.int32))
            thrs.append(t.threshold.astype(np.float32))
            lefts.append(t.children_left.astype(np.int32))
            rights.append(t.children_right.astype(np.int32))
            v = t.value.reshape(n, -1)
            tot = v.sum(axis=1)
            p = np.where(tot > 0, v[:, 1] / np.where(tot > 0, tot, 1), 0.0).astype(np.float32)
            p[t.children_left != -1] = 0.0      # only leaves carry a probability
            probs.append(p)
            offs.append(offs[-1] + n)
    return {"feature": np.concatenate(feats), "threshold": np.concatenate(thrs), "left": np.concatenate(lefts),
            "right": np.concatenate(rights), "prob": np.concatenate(probs), "offset": np.array(offs, np.int64),
            "n_features": np.array([forests[0].n_features_in_], np.int32)}


class FlatForest:
    def __init__(self, table: dict):
        self.t = {k: np.asarray(v) for k, v in table.items()}
        self.n_features = int(self.t["n_features"].ravel()[0])

    def score(self, X):
        """Mean leaf probability over all trees. X: (n, d)."""
        X = np.asarray(X, np.float32)
        if X.ndim != 2 or X.shape[1] != self.n_features:
            raise ValueError(f"expected (n, {self.n_features}) features, got {X.shape}")
        n = X.shape[0]
        off = self.t["offset"]
        acc = np.zeros(n, np.float64)
        ar = np.arange(n)
        for k in range(len(off) - 1):
            s, e = int(off[k]), int(off[k + 1])
            feat, thr = self.t["feature"][s:e], self.t["threshold"][s:e]
            lf, rt, pr = self.t["left"][s:e], self.t["right"][s:e], self.t["prob"][s:e]
            node = np.zeros(n, np.int64)
            while True:
                leaf = lf[node] == -1
                if leaf.all():
                    break
                go_left = X[ar, np.maximum(feat[node], 0)] <= thr[node]
                node = np.where(leaf, node, np.where(go_left, lf[node], rt[node]))
            acc += pr[node]
        return acc / max(len(off) - 1, 1)

    def save(self, path):
        np.savez_compressed(path, **self.t)            # same arrays; about a third of the size on disk

    @classmethod
    def load(cls, path):
        return cls(dict(np.load(path, allow_pickle=False)))


def quantile_grid(reference_scores, knots: int = KNOTS):
    """The score distribution of a fixed, label-free reference population, as `knots` quantiles."""
    return np.quantile(np.asarray(reference_scores, np.float64), np.linspace(0.0, 1.0, knots))


def apply_grid(grid, v):
    return np.interp(v, grid, np.linspace(0.0, 1.0, len(grid)))


def blend(s_comp, s_esm, grid_comp, grid_esm, w_comp: float = 0.2):
    return w_comp * apply_grid(grid_comp, s_comp) + (1.0 - w_comp) * apply_grid(grid_esm, s_esm)
