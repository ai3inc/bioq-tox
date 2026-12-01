"""Fit the DEPLOYED model: the rule frozen in selected.json, refitted on every row of the matched sample (all dates, all folds).

Its thresholds cannot come from the training rows (their scores are in-sample), so they come from out-of-fold scores: 5 folds grouped by the 30%
clusters, each fold scored by a model that never saw its clusters (homology search and learned arm alike). The deployed model itself has therefore NO
held-out evaluation: the numbers in the model card are those of the protocol runs of the same recipe.

    python -m biotox.toxin.deploy --data DATA --work WORK --out MODEL_DIR --mmseqs mmseqs
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import time

import numpy as np

from . import arms as A
from . import data as D
from . import evaluate as E
from . import homology as H
from .experiment import load_state
from ..esm import ESM_LAYER, ESM_MODEL, ESM_REVISION
from ..heads import FlatForest, flatten_forests

N_FOLDS = 5


def _fold5(rep, seed=20261201):
    return int(hashlib.sha256(f"deploy:{seed}:{rep}".encode()).hexdigest()[:8], 16) % N_FOLDS


def _fit_learned_for_rule(tab, rule, log):
    p = rule["params"]
    fam = rule["family"]
    if fam in ("LR", "B_H_LR"):
        return A.fit_learned(tab, log, lr_grid=(p["C"],), with_rf=False)
    if fam in ("RF", "B_H_RF"):
        return A.fit_learned(tab, log, lr_grid=(), with_rf=True)
    return {}


def _learned_scores(models, rule, tab):
    fam = rule["family"]
    if fam == "H":
        return None
    sc = A.score_learned(models, tab)
    return sc[f"lr_{rule['params']['C']}"] if fam in ("LR", "B_H_LR") else sc["rf"]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", required=True); ap.add_argument("--work", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--mmseqs", default=None); ap.add_argument("--threads", type=int, default=16)
    ap.add_argument("--esm-dir", default=None)
    a = ap.parse_args(argv)
    log = lambda *x: print(time.strftime("%H:%M:%S"), *x, flush=True)
    sel = json.load(open(os.path.join(a.work, "selected.json")))
    rule = sel["rule"]
    sets, emb_index, E_, best, (matched, natural, background) = load_state(a.data, a.work)
    rows = sorted(matched, key=lambda r: r["accession"])
    U = A.Table(rows, emb_index, E_, None)
    folds = np.array([_fold5(r["cluster"]) for r in rows])
    fam = rule["family"]
    oof_h = np.zeros(len(rows)); oof_l = np.zeros(len(rows)); oof_d = np.zeros(len(rows))
    for k in range(N_FOLDS):
        tr_i, te_i = np.flatnonzero(folds != k), np.flatnonzero(folds == k)
        sub = lambda ix: A.Table([rows[i] for i in ix], emb_index, E_, None)
        tr, te = sub(tr_i), sub(te_i)
        log(f"fold {k}: train {len(tr_i)} held {len(te_i)}")
        db = H.ReferenceDB_from(tr.rows, os.path.join(a.work, f"deploy_fold{k}"), a.mmseqs, a.threads)
        hits = db.search([(r["accession"], r["seq"]) for r in te.rows])
        bp = H.best_per_label(hits, te.acc, {r["accession"]: r["label"] for r in tr.rows})
        oof_h[te_i] = [H.homology_score(bp[x]) for x in te.acc]
        models = _fit_learned_for_rule(tr, rule, log)
        l = _learned_scores(models, rule, te)
        if l is not None:
            oof_l[te_i] = l
        mu, P = A.mahalanobis_fit(tr.X)
        oof_d[te_i] = A.mahalanobis(te.X, mu, P)
    neg = U.y == 0
    p = rule["params"]
    grids = {}
    if fam == "H":
        raw = oof_h
    elif fam in ("LR", "RF"):
        raw = oof_l
    else:
        g_h, g_l = E.knots_of(oof_h[neg]), E.knots_of(oof_l[neg])
        grids["grid_h"], grids["grid_l"] = g_h, g_l
        raw = p["w"] * E.apply_knots(g_h, oof_h) + (1 - p["w"]) * E.apply_knots(g_l, oof_l)
    final_knots = E.knots_of(raw[neg], 2001)
    grids["final"] = final_knots
    score_oof = E.apply_knots(final_knots, raw)
    thr = {"flag_score": 0.99, "unsure_score": 0.95, "ood_distance": float(np.quantile(oof_d, 0.995))}
    # OOF performance of the recipe on all data (NOT the headline: the protocol tests are)
    oof_report = {"auroc": E.auroc(U.y, raw), "flag_recall": float((score_oof[U.y == 1] >= 0.99).mean()), "flag_fpr": float((score_oof[neg] >= 0.99).mean()),
                  "n": len(rows), "positives": int(U.y.sum())}
    log("oof", oof_report)
    # final refit on everything
    models = _fit_learned_for_rule(U, rule, log)
    mu, P = A.mahalanobis_fit(U.X)
    out = a.out
    os.makedirs(out, exist_ok=True)
    if fam in ("LR", "B_H_LR"):
        models[f"lr_{p['C']}"].save(os.path.join(out, "lr_head.npz"))
    if fam in ("RF", "B_H_RF"):
        export_forest(models["rf"], os.path.join(out, "forest.npz"))
    np.savez(os.path.join(out, "grids.npz"), **grids)
    np.savez(os.path.join(out, "ood.npz"), mu=mu.astype(np.float32), precision=P.astype(np.float32))
    with gzip.open(os.path.join(out, "ref_all.fasta.gz"), "wt") as f:
        for r in rows:
            f.write(f">{r['accession']}\n{r['seq']}\n")
    with gzip.open(os.path.join(out, "ref_meta.tsv.gz"), "wt") as f:
        f.write("accession\tlabel\tfamily\tgroup\tcreated\n")
        for r in rows:
            f.write(f"{r['accession']}\t{r['label']}\t{r['family']}\t{r['group']}\t{r['created']}\n")
    esm_pins = json.load(open(os.path.join(a.esm_dir, "PINS.json"))) if a.esm_dir else {}
    cfg = {"format": 1, "rule": rule, "thresholds": thr, "esm": {"model": ESM_MODEL, "revision": ESM_REVISION, "layer": ESM_LAYER,
                                                                  "safetensors_sha256": esm_pins.get("files", {}).get("model.safetensors", {}).get("sha256")},
           "reference": {"sequences": len(rows), "toxins": int(U.y.sum()), "non_toxins": int(neg.sum())},
           "mmseqs": {"search_args": list(H.SEARCH_ARGS), "format": H.FORMAT}, "oof_recipe_check": oof_report, "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    json.dump(cfg, open(os.path.join(out, "config.json"), "w"), indent=1, default=float)
    write_manifest(out)
    log("model written to", out)


def export_forest(forest: FlatForest, path):
    """Compact export of a flat forest: int16 features and node links, float32 thresholds, float16 leaf probabilities (compressed npz).
    Node links are per-tree local when every tree is below 32,768 nodes; a flat offset table is kept so that evaluation is unchanged."""
    t = forest.t
    off = t["offset"]
    sizes = np.diff(off)
    if sizes.max() >= 32768:
        raise ValueError("a tree has more than 32,767 nodes; use the plain export")
    left = t["left"].copy(); right = t["right"].copy()
    for k in range(len(off) - 1):
        s, e = int(off[k]), int(off[k + 1])
        # children indices in a flat table from `flatten_forests` are tree-local already (sklearn node ids); nothing to shift
        pass
    np.savez_compressed(path, feature=t["feature"].astype(np.int16), threshold=t["threshold"].astype(np.float32), left=left.astype(np.int16),
                        right=right.astype(np.int16), prob=t["prob"].astype(np.float16), offset=off.astype(np.int64), n_features=t["n_features"])


def write_manifest(directory):
    files = {}
    for name in sorted(os.listdir(directory)):
        if name in ("MANIFEST.json",) or name.startswith("_"):
            continue
        h = hashlib.sha256()
        with open(os.path.join(directory, name), "rb") as f:
            for c in iter(lambda: f.read(1 << 20), b""):
                h.update(c)
        files[name] = h.hexdigest()
    json.dump({"files": files, "format": 1}, open(os.path.join(directory, "MANIFEST.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
