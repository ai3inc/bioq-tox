"""Scoring with a trained toxin-likeness model directory (plain arrays + JSON + the reference FASTA; nothing is pickled).

    model/
      config.json        rule (family, parameters), thresholds, ESM pin, reference counts, data provenance
      lr_head.npz        logistic head on the ESM-2 embedding            (when the rule uses it)
      forest.npz         flat random forest on the ESM-2 embedding       (when the rule uses it)
      grids.npz          ECDF knots: the homology arm, the learned arm (for blends) and the final score
      ood.npz            mean and precision matrix of the training embeddings (out-of-domain distance)
      ref_all.fasta.gz   every training sequence (toxins and sampled non-toxins) -> MMseqs2 database
      ref_meta.tsv.gz    accession, label, family, taxon group, created

A model needs the embedder (ESM-2 650M, pinned; `biotox.toxin.embed.ProteinEmbedder`) only when its rule uses a learned arm, and MMseqs2 always.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import os

import numpy as np

from ..heads import FlatForest, LogisticHead
from . import homology as H
from .arms import mahalanobis
from .data import valid_sequence
from .evaluate import apply_knots

CALLS = ("flag", "unsure", "clear", "out_of_domain")
APPLICABILITY = (("in", 0.60), ("near", 0.30), ("out", 0.0))


def applicability(ident: float) -> str:
    for name, lo in APPLICABILITY:
        if ident >= lo:
            return name
    return "out"


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def verify_manifest(directory) -> dict:
    man = json.load(open(os.path.join(directory, "MANIFEST.json")))
    for name, want in man["files"].items():
        got = sha256_file(os.path.join(directory, name))
        if got != want:
            raise ValueError(f"sha256 mismatch for {name}")
    return man


def read_meta(directory) -> dict:
    meta = {}
    with gzip.open(os.path.join(directory, "ref_meta.tsv.gz"), "rt") as f:
        header = next(f).rstrip("\n").split("\t")
        for ln in f:
            d = dict(zip(header, ln.rstrip("\n").split("\t")))
            meta[d["accession"]] = {"label": int(d["label"]), "family": d["family"], "group": d["group"], "created": d["created"]}
    return meta


class ToxinModel:
    def __init__(self, directory, embed=None, db=None, mmseqs=None, threads=2, workdir=None, check=True):
        self.dir = directory
        if check:
            verify_manifest(directory)
        self.cfg = json.load(open(os.path.join(directory, "config.json")))
        self.rule = self.cfg["rule"]
        self.thr = self.cfg["thresholds"]
        z = np.load(os.path.join(directory, "grids.npz"), allow_pickle=False)
        self.knots = {k: z[k] for k in z.files}
        o = np.load(os.path.join(directory, "ood.npz"), allow_pickle=False)
        self.mu, self.P = o["mu"].astype(np.float64), o["precision"].astype(np.float64)
        fam = self.rule["family"]
        self.lr = LogisticHead.load(os.path.join(directory, "lr_head.npz")) if fam in ("LR", "B_H_LR") else None
        self.forest = FlatForest.load(os.path.join(directory, "forest.npz")) if fam in ("RF", "B_H_RF") else None
        self.meta = read_meta(directory)
        self._embed = embed
        self._db = db
        self.mmseqs, self.threads = mmseqs, threads
        self.workdir = workdir or os.path.join(directory, "_db")

    # ---- parts
    def database(self):
        if self._db is None:
            fa = os.path.join(self.workdir, "ref_all.fasta")
            os.makedirs(self.workdir, exist_ok=True)
            if not os.path.exists(fa):
                with gzip.open(os.path.join(self.dir, "ref_all.fasta.gz"), "rb") as src, open(fa, "wb") as dst:
                    dst.write(src.read())
            self._db = H.ReferenceDB(fa, self.workdir, self.mmseqs, self.threads)
        return self._db

    def embedder(self):
        if self._embed is None:
            from .embed import ProteinEmbedder
            e = self.cfg["esm"]
            self._embed = ProteinEmbedder(model=e.get("local_dir") or e["model"], revision=e["revision"], layer=e["layer"])
        return self._embed

    def needs_embedding(self) -> bool:
        return True            # the out-of-domain distance uses the embedding for every rule

    def raw(self, h: np.ndarray, X: np.ndarray) -> np.ndarray:
        fam, p = self.rule["family"], self.rule["params"]
        if fam == "H":
            return h
        l = self.lr.score(X) if fam in ("LR", "B_H_LR") else self.forest.score(X)
        if fam in ("LR", "RF"):
            return l
        w = p["w"]
        return w * apply_knots(self.knots["grid_h"], h) + (1.0 - w) * apply_knots(self.knots["grid_l"], l)

    # ---- main entry
    def score(self, seqs):
        """One dict per sequence. Raises ValueError for a sequence that is not 36-1000 standard residues (callers validate first)."""
        for s in seqs:
            if not valid_sequence(s):
                raise ValueError("sequence must be 36-1000 residues of the 20 standard amino acids")
        queries = [(f"q{i}", s) for i, s in enumerate(seqs)]
        hits = self.database().search(queries)
        best = H.best_per_label(hits, [q for q, _ in queries], {a: m["label"] for a, m in self.meta.items()})
        h = np.array([H.homology_score(best[q]) for q, _ in queries])
        X = self.embedder()(list(seqs))
        raw = self.raw(h, X)
        score = apply_knots(self.knots["final"], raw)
        dist = mahalanobis(X, self.mu, self.P)
        out = []
        for i, (q, s) in enumerate(queries):
            b = best[q]
            ident = H.novelty(b)
            ood = bool(dist[i] > self.thr["ood_distance"])
            call = "out_of_domain" if ood else "flag" if score[i] >= self.thr["flag_score"] else "unsure" if score[i] >= self.thr["unsure_score"] else "clear"
            nt = b["toxin"]
            out.append({"length": len(s), "score": round(float(score[i]), 4), "call": call,
                        "applicability": {"band": applicability(ident), "identity": round(float(ident), 3),
                                          "nearest_label": ("none" if b["any"] is None else "toxin" if self.meta[b["any"]["target"]]["label"] else "non_toxin")},
                        "homology": {"score": round(float(h[i]), 3)},
                        "nearest_toxin": None if nt is None else {"accession": nt["target"], "identity": round(nt["fident"], 3), "coverage": round(nt["qcov"], 3),
                                                                  "identity_x_coverage": round(nt["ident_q"], 3), "family": self.meta[nt["target"]]["family"],
                                                                  "taxon_group": self.meta[nt["target"]]["group"]},
                        "out_of_domain_distance": round(float(dist[i]), 2)})
        return out
