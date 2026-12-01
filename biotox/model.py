"""A trained model is a directory of plain arrays plus a small JSON file:

  comp_head.npz    LogisticHead on the 26 composition features
  esm_forest.npz   FlatForest on ESM-2 embeddings
  grids.npz        grid_comp, grid_esm  (quantile grids of a label-free reference population)
  config.json      esm model + pinned revision + layer, blend weight, flag threshold, flag rate
"""
from __future__ import annotations

import json
import os

import numpy as np

from .features import comp_feat, valid_sequence
from .heads import FlatForest, LogisticHead, blend


class BioToxModel:
    def __init__(self, comp: LogisticHead, forest: FlatForest, grid_comp, grid_esm, config: dict, embed=None):
        self.comp, self.forest, self.config = comp, forest, config
        self.grid_comp, self.grid_esm = np.asarray(grid_comp), np.asarray(grid_esm)
        self._embed = embed

    @classmethod
    def load(cls, directory, embed=None):
        cfg = json.load(open(os.path.join(directory, "config.json")))
        g = np.load(os.path.join(directory, "grids.npz"), allow_pickle=False)
        return cls(LogisticHead.load(os.path.join(directory, "comp_head.npz")),
                   FlatForest.load(os.path.join(directory, "esm_forest.npz")),
                   g["grid_comp"], g["grid_esm"], cfg, embed)

    def save(self, directory):
        os.makedirs(directory, exist_ok=True)
        self.comp.save(os.path.join(directory, "comp_head.npz"))
        self.forest.save(os.path.join(directory, "esm_forest.npz"))
        np.savez(os.path.join(directory, "grids.npz"), grid_comp=self.grid_comp, grid_esm=self.grid_esm)
        json.dump(self.config, open(os.path.join(directory, "config.json"), "w"), indent=1)

    def embedder(self):
        if self._embed is None:
            from .esm import EsmEmbedder
            c = self.config
            self._embed = EsmEmbedder(c["esm_model"], c["esm_revision"], c["esm_layer"])
        return self._embed

    def raw_scores(self, seqs):
        s_comp = self.comp.score(comp_feat(seqs))
        s_esm = self.forest.score(self.embedder()(seqs))
        return s_comp, s_esm

    def score(self, seqs):
        """One dict per sequence. A score is a rank score in 0..1 for ordering candidates, not a probability.
        A sequence that is not 5-200 standard residues gets an error entry, never a score."""
        good = [i for i, s in enumerate(seqs) if valid_sequence(s)]
        res = [{"seq": s, "error": "not a 5-200 residue sequence of the 20 standard amino acids"} for s in seqs]
        if good:
            q = [seqs[i] for i in good]
            s_comp, s_esm = self.raw_scores(q)
            b = blend(s_comp, s_esm, self.grid_comp, self.grid_esm, self.config.get("w_comp", 0.2))
            thr = self.config.get("threshold")
            for k, i in enumerate(good):
                res[i] = {"seq": seqs[i], "score": float(b[k]), "composition_score": float(s_comp[k]),
                          "esm_forest_score": float(s_esm[k]), **({"flag": bool(b[k] >= thr)} if thr is not None else {})}
        return res
