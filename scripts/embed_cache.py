"""Embed sequences with the pinned ESM-2 once and keep the vectors in one .npz (so evaluation and training never repeat it).

    python scripts/embed_cache.py --seqs all_seqs.txt --out emb.npz [--model /path/to/local/snapshot] [--device cpu]

--seqs   one sequence per line. --model defaults to the pinned Hugging Face revision; give a local snapshot directory
         that you verified (sha256 of model.safetensors against the Hugging Face LFS hash) to stay offline.
Resumable: vectors already in --out are kept. The array `E` is float32 (n, 1280), `seqs` the matching sequences.
"""
import argparse
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from biotox.esm import ESM_LAYER, ESM_MODEL, ESM_REVISION, EsmEmbedder   # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--seqs", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--model", default=ESM_MODEL)
    ap.add_argument("--device", default=None)
    ap.add_argument("--chunk", type=int, default=256)
    ap.add_argument("--batch", type=int, default=16)
    a = ap.parse_args()
    want = sorted({ln.strip().upper() for ln in open(a.seqs) if ln.strip()}, key=lambda s: (len(s), s))
    have = {}
    if os.path.exists(a.out):
        z = np.load(a.out, allow_pickle=False)
        have = {str(s): v for s, v in zip(z["seqs"], z["E"])}
    todo = [s for s in want if s not in have]
    print(f"{len(want)} sequences, {len(have)} cached, {len(todo)} to embed", flush=True)
    emb = EsmEmbedder(a.model, ESM_REVISION, ESM_LAYER, device=a.device, batch=a.batch)
    t0 = time.time()
    for k in range(0, len(todo), a.chunk):
        part = todo[k:k + a.chunk]
        E = emb(part)
        for s, v in zip(part, E):
            have[s] = v
        keys = sorted(have)
        np.savez(a.out + ".tmp.npz", seqs=np.array(keys), E=np.stack([have[s] for s in keys]).astype(np.float32))
        os.replace(a.out + ".tmp.npz", a.out)
        print(f"{min(k + a.chunk, len(todo))}/{len(todo)}  {time.time() - t0:.0f}s", flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    main()
