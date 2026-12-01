"""Fit a model from your own labelled peptides. The data are yours: this repository ships none (see DATA_PROVENANCE.md).

  train file      TSV with a header: seq, label (0/1) and optionally weight
  reference file  one sequence per line, NOT in the training file and without labels. Its scores define the
                  quantile grids, so choose a population that looks like what you will score. Scoring the
                  training rows instead would map the forest's overfitted in-sample scores.

Recipe (the architecture and hyper-parameters of the BioTox service): logistic regression on 26 composition features
(C=0.1, balanced); five random forests of 500 trees (min_samples_leaf=3, balanced) on ESM-2 650M layer-33 mean
embeddings, seeds 20261127, 11, 23, 37, 41, flattened into one table; blend 0.2 / 0.8 on 999-knot quantile grids; the
flag threshold is the (1 - flag_rate) quantile of the blend on the reference population (default flag rate 0.1963).
"""
from __future__ import annotations

import csv
import json

import numpy as np

from .esm import ESM_LAYER, ESM_MODEL, ESM_REVISION
from .features import comp_feat, valid_sequence
from .heads import FlatForest, LogisticHead, blend, flatten_forests, quantile_grid
from .model import BioToxModel

SEEDS = (20261127, 11, 23, 37, 41)


def read_training(path):
    seqs, y, w = [], [], []
    with open(path, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            s = r["seq"].strip().upper()
            if not valid_sequence(s):
                continue
            seqs.append(s); y.append(int(r["label"])); w.append(float(r.get("weight") or 1.0))
    if len(set(y)) != 2:
        raise ValueError("the training file needs both labels (0 and 1) after dropping invalid sequences")
    return seqs, np.array(y, int), np.array(w, float)


def read_reference(path):
    out = [ln.strip().upper() for ln in open(path) if ln.strip()]
    out = [s for s in out if valid_sequence(s)]
    if len(out) < 50:
        raise ValueError("the reference population needs at least 50 valid sequences")
    return out


def train(seqs, y, weights, reference, embed, out_dir=None, trees=500, leaf=3, seeds=SEEDS, flag_rate=0.1963, w_comp=0.2,
          esm_model=ESM_MODEL, esm_revision=ESM_REVISION, esm_layer=ESM_LAYER, extra_config=None):
    from sklearn.ensemble import RandomForestClassifier
    if set(seqs) & set(reference):
        raise ValueError("the reference population must not contain training sequences")
    comp = LogisticHead.fit(comp_feat(seqs), y, weights)
    E = embed(seqs)
    forests = [RandomForestClassifier(n_estimators=trees, min_samples_leaf=leaf, class_weight="balanced", random_state=sd, n_jobs=-1)
               .fit(E, y, sample_weight=weights) for sd in seeds]
    forest = FlatForest(flatten_forests(forests))
    s_comp = comp.score(comp_feat(reference))
    s_esm = forest.score(embed(reference))
    g_comp, g_esm = quantile_grid(s_comp), quantile_grid(s_esm)
    b = blend(s_comp, s_esm, g_comp, g_esm, w_comp)
    cfg = {"esm_model": esm_model, "esm_revision": esm_revision, "esm_layer": esm_layer, "w_comp": w_comp,
           "flag_rate": flag_rate, "threshold": float(np.quantile(b, 1.0 - flag_rate)), "n_train": len(seqs),
           "n_reference": len(reference), "trees": trees * len(seeds), "format": 1, **(extra_config or {})}
    m = BioToxModel(comp, forest, g_comp, g_esm, cfg, embed)
    if out_dir:
        m.save(out_dir)
    return m


def train_cytotoxicity(seqs, y, weights, reference, embed, C=0.1):
    """Human-cell cytotoxicity head: standardised ESM-2 vectors -> logistic regression (C=0.1, class-balanced). Returns
    (LogisticHead, quantile grid of its scores on the label-free reference). The reference must not contain training rows."""
    if set(seqs) & set(reference):
        raise ValueError("the reference population must not contain training sequences")
    head = LogisticHead.fit(embed(seqs), y, weights, C=C)
    return head, quantile_grid(head.score(embed(reference)))
