"""ESM-2 650M embeddings of 36-1000 residue proteins: the same pinned model, layer and pooling as the peptide model (`biotox.esm`),
batched by a token budget so that long and short proteins both run efficiently, in float32 so that a CPU service and a GPU run agree."""
from __future__ import annotations

import os

import numpy as np

from ..esm import MAX_LEN, EsmEmbedder, pool_mean_excluding_special


class ProteinEmbedder(EsmEmbedder):
    def __init__(self, *a, token_budget: int = 24000, half=False, **k):
        super().__init__(*a, half=half, **k)
        self.token_budget = token_budget

    def __call__(self, seqs):
        torch = self.torch
        out = np.zeros((len(seqs), self.model.config.hidden_size), np.float32)
        order = sorted(range(len(seqs)), key=lambda i: len(seqs[i]))
        k = 0
        with torch.no_grad():
            while k < len(order):
                n, longest = 0, 0
                while k + n < len(order):
                    L = min(len(seqs[order[k + n]]), MAX_LEN - 2) + 2
                    if n and max(longest, L) * (n + 1) > self.token_budget:
                        break
                    longest, n = max(longest, L), n + 1
                sel = order[k:k + n]
                b = self.tok([seqs[i][:MAX_LEN - 2] for i in sel], return_tensors="pt", padding=True, truncation=True,
                             max_length=MAX_LEN).to(self.dev)
                h = self.model(**b).hidden_states[self.layer].float().cpu().numpy()
                v = pool_mean_excluding_special(h, b["attention_mask"].cpu().numpy())
                for j, i in enumerate(sel):
                    out[i] = v[j]
                k += n
        return out


def embed_to_file(seqs, path: str, embedder, chunk: int = 4096, log=print) -> np.ndarray:
    """Embed `seqs` chunk by chunk, keeping finished chunks on disk (`path`.part*.npy) so an interrupted run resumes. Writes `path` (.npy)."""
    parts = []
    for c, s in enumerate(range(0, len(seqs), chunk)):
        pp = f"{path}.part{c:04d}.npy"
        if os.path.exists(pp):
            parts.append(np.load(pp)); continue
        part = embedder(seqs[s:s + chunk])
        np.save(pp, part); parts.append(part)
        log(f"embedded {min(s + chunk, len(seqs))}/{len(seqs)}")
    E = np.concatenate(parts) if parts else np.zeros((0, 1280), np.float32)
    np.save(path, E)
    for c in range(len(parts)):
        os.remove(f"{path}.part{c:04d}.npy")
    return E
