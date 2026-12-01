"""Write tests/data/canary.npz: fixed sequences, their ESM-2 vectors (made on a pod with the pinned ESM-2) and the scores
a released model gives them. tests/test_release.py reloads the model directory and must reproduce these scores from the
stored vectors, without ESM.

    python scripts/make_canary.py --model models/biotox-dbaasp-v1 --emb emb.npz --out tests/data/canary.npz
"""
import argparse
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from biotox import BioToxModel, blend, comp_feat   # noqa: E402

CANARY = [
    "GIGAVLKVLTTGLPALISWIKRKRQQ",                 # melittin (bee venom): strongly hemolytic
    "GIGKFLHSAKKFGKAFVGEIMNS",                    # magainin 2
    "LLGDFFRKSKEKIGKEFKRIVQRIKDFLRNLVPRTES",      # LL-37
    "ILPWKWPWWPWRR",                              # indolicidin
    "TRSSRAGLQFPVGRVHRLLRK",                      # buforin II
    "KWKLFKKIEKVGQNIRDGIIKAGPAVAVVGQATQIAK",      # cecropin A
    "RGGRLCYCRRRFCVCVGR",                         # protegrin-1
    "FLPLIGRVLSGIL",                              # temporin-like
    "GLFDIVKKVVGALGSL",                           # a short alpha-helical peptide
    "AAAAAAAAAAAAAAAA",                           # poly-alanine
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", required=True)
    ap.add_argument("--emb", required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    z = np.load(a.emb, allow_pickle=False)
    table = {str(s): v for s, v in zip(z["seqs"], z["E"])}
    E = np.stack([table[s] for s in CANARY]).astype(np.float32)
    m = BioToxModel.load(a.model)
    s_comp = m.comp.score(comp_feat(CANARY))
    s_esm = m.forest.score(E)
    b = blend(s_comp, s_esm, m.grid_comp, m.grid_esm, m.config["w_comp"])
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    extra = {"cyto": m.cytotoxicity_scores(CANARY, E)} if m.cyto is not None else {}
    np.savez_compressed(a.out, seqs=np.array(CANARY), E=E, comp=s_comp, esm=s_esm, blend=b,
                        flag=(b >= m.config["threshold"]), threshold=np.array([m.config["threshold"]]), **extra)
    cy = extra.get("cyto", [float("nan")] * len(CANARY))
    for s, c, e, x, k in zip(CANARY, s_comp, s_esm, b, cy):
        print(f"{s:40s} comp {c:+.4f} esm {e:.4f} blend {x:.4f} cyto {k:.4f} {'FLAG' if x >= m.config['threshold'] else ''}")


if __name__ == "__main__":
    main()
