"""ESM-2 embeddings, mean-pooled over the residues only.

The arm was trained on vectors whose mean EXCLUDES the start (CLS) and end (EOS) tokens. Pooling over the raw attention
mask includes them, which is a different vector the heads never saw (a gap of up to 0.17 in score on a probe).
`pool_mean_excluding_special` is therefore tested on its own, and `EsmEmbedder` only calls it.
"""
from __future__ import annotations

import numpy as np

ESM_MODEL = "facebook/esm2_t33_650M_UR50D"
ESM_REVISION = "08e4846e537177426273712802403f7ba8261b6c"   # pinned: the run-time model must be the one the heads were fitted on
ESM_LAYER = 33
MAX_LEN = 1024


def pool_mean_excluding_special(hidden, attention_mask):
    """hidden: (n, L, d) float; attention_mask: (n, L) 0/1 with the CLS at 0 and the EOS at the last 1.
    Returns (n, d): the mean over the tokens between them."""
    h = np.asarray(hidden, np.float32)
    m = np.asarray(attention_mask).copy()
    m[:, 0] = 0
    m[np.arange(m.shape[0]), np.asarray(attention_mask).sum(1) - 1] = 0
    m = m[..., None].astype(np.float32)
    return (h * m).sum(axis=1) / np.maximum(m.sum(axis=1), 1.0)


class EsmEmbedder:
    """Loads the pinned ESM-2 model once. Needs `pip install biotox[esm]`."""

    def __init__(self, model=ESM_MODEL, revision=ESM_REVISION, layer=ESM_LAYER, device=None, batch=16, half=None):
        import torch
        from transformers import AutoTokenizer, EsmModel
        self.torch, self.layer, self.batch = torch, layer, batch
        self.dev = device or ("cuda" if torch.cuda.is_available() else "cpu")
        self.tok = AutoTokenizer.from_pretrained(model, revision=revision)
        self.model = EsmModel.from_pretrained(model, revision=revision, output_hidden_states=True).eval().to(self.dev)
        if half if half is not None else self.dev == "cuda":      # default: half precision on a GPU (the peptide service); `half=False` keeps float32
            self.model = self.model.half()

    def __call__(self, seqs):
        torch = self.torch
        out = np.zeros((len(seqs), self.model.config.hidden_size), np.float32)
        order = sorted(range(len(seqs)), key=lambda i: len(seqs[i]))    # similar lengths together: little padding
        with torch.no_grad():
            for k in range(0, len(order), self.batch):
                sel = order[k:k + self.batch]
                b = self.tok([seqs[i][:MAX_LEN] for i in sel], return_tensors="pt", padding=True,
                             truncation=True, max_length=MAX_LEN).to(self.dev)
                h = self.model(**b).hidden_states[self.layer].float().cpu().numpy()
                v = pool_mean_excluding_special(h, b["attention_mask"].cpu().numpy())
                for j, i in enumerate(sel):
                    out[i] = v[j]
        return out
