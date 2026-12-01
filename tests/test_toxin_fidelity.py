"""Fidelity of this code against a running ptox-toxin service. Skipped unless the service is given:

    PTOX_BASE=https://ptox-toxin.onpod.ai PTOX_TOK=<token> PTOX_ESM_DIR=/path/to/esm2_650m MMSEQS=/path/to/mmseqs \\
        pytest -q tests/test_toxin_fidelity.py

PTOX_ESM_DIR is a local copy of the pinned ESM-2 files (facebook/esm2_t33_650M_UR50D @ 08e4846e..., safetensors only). The test scores the same
sequences with `ToxinModel` (weights/toxin-0.1) on this machine and with the service, and requires the same call, the same nearest known toxin and a score
within 1e-3. How it was run for the 0.1 release is recorded in docs/FIDELITY_TOXIN.md.
"""
import json
import os
import urllib.request

import numpy as np
import pytest

BASE, TOK, ESM = os.environ.get("PTOX_BASE"), os.environ.get("PTOX_TOK"), os.environ.get("PTOX_ESM_DIR")
pytestmark = pytest.mark.skipif(not (BASE and TOK and ESM), reason="needs a running service (PTOX_BASE, PTOX_TOK) and a local ESM-2 copy (PTOX_ESM_DIR)")
HERE = os.path.dirname(os.path.abspath(__file__))
MODEL = os.path.join(os.path.dirname(HERE), "weights", "toxin-0.1")


def fasta(path, n):
    out, cur = [], None
    for ln in open(path):
        if ln.startswith(">"):
            cur = [ln[1:].split()[0], ""]; out.append(cur)
        else:
            cur[1] += ln.strip()
    return [(a, s) for a, s in out if 36 <= len(s) <= 1000][:n]


def service(seqs):
    req = urllib.request.Request(BASE.rstrip("/") + "/score", data=json.dumps({"seqs": seqs}).encode(),
                                 headers={"Authorization": "Bearer " + TOK, "Content-Type": "application/json", "User-Agent": "biotox-fidelity/1"})
    with urllib.request.urlopen(req, timeout=300) as r:
        return json.loads(r.read())["results"]


def test_local_equals_service():
    from biotox.toxin.score import ToxinModel
    tox = fasta(os.path.join(os.path.dirname(MODEL), "toxin-0.1-reference_toxins.fasta"), 400)[::40]          # 10 reference toxins spread over the file
    rng = np.random.default_rng(5)
    other = ["".join(rng.choice(list("ACDEFGHIKLMNPQRSTVWY"), n)) for n in (40, 120, 300)]                        # three unrelated random sequences
    seqs = [s for _, s in tox] + other
    m = ToxinModel(MODEL, mmseqs=os.environ.get("MMSEQS"), threads=2)
    m.cfg["esm"]["local_dir"] = ESM
    local = m.score(seqs)
    remote = []
    for i in range(0, len(seqs), 4):
        remote += service(seqs[i:i + 4])
    for a, b in zip(local, remote):
        assert a["call"] == b["call"]
        assert abs(a["score"] - b["score"]) < 1e-3
        assert (a["nearest_toxin"] or {}).get("accession") == (b["nearest_toxin"] or {}).get("accession")
        assert a["applicability"]["band"] == b["applicability"]["band"]
