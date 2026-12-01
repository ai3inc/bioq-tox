"""The released weights (models/biotox-dbaasp-v1) load on a CPU with NumPy only and reproduce stored canary scores for ten
fixed sequences from their stored ESM-2 vectors. No ESM, no GPU, no download, no data."""
import hashlib
import json
import os

import numpy as np
import pytest

from biotox import BioToxModel, FlatForest, LogisticHead, blend, comp_feat
from biotox.esm import ESM_LAYER, ESM_MODEL, ESM_REVISION

ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
MODEL = os.path.join(ROOT, "models", "biotox-dbaasp-v1")
CANARY = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "canary.npz")

pytestmark = pytest.mark.skipif(not os.path.isdir(MODEL), reason="models/biotox-dbaasp-v1 is not present in this checkout")


@pytest.fixture(scope="module")
def canary():
    z = np.load(CANARY, allow_pickle=False)
    return {k: z[k] for k in z.files}


def test_files_match_their_recorded_hashes():
    sums = dict(reversed(ln.split("  ", 1)) for ln in open(os.path.join(MODEL, "SHA256SUMS")).read().splitlines() if ln.strip())
    assert set(sums) == {"comp_head.npz", "esm_forest.npz", "grids.npz", "config.json", "cyto_head.npz"}
    assert set(os.listdir(MODEL)) == set(sums) | {"SHA256SUMS"}              # nothing unlisted ships in the directory
    for name, want in sums.items():
        assert hashlib.sha256(open(os.path.join(MODEL, name), "rb").read()).hexdigest() == want, name


def test_no_pickles_and_size_budget():
    for name in ("comp_head.npz", "esm_forest.npz", "grids.npz", "cyto_head.npz"):
        with np.load(os.path.join(MODEL, name), allow_pickle=False) as z:      # raises on an object (pickled) array
            assert all(z[k].dtype != object for k in z.files), name
    assert os.path.getsize(os.path.join(MODEL, "esm_forest.npz")) < 15 * 2 ** 20
    assert sum(os.path.getsize(os.path.join(MODEL, f)) for f in os.listdir(MODEL)) < 20 * 2 ** 20


def test_config_pins_the_embedding_model_and_describes_the_training_data():
    cfg = json.load(open(os.path.join(MODEL, "config.json")))
    assert (cfg["esm_model"], cfg["esm_revision"], cfg["esm_layer"]) == (ESM_MODEL, ESM_REVISION, ESM_LAYER)
    assert cfg["name"] == "biotox-dbaasp-v1" and "DBAASP" in cfg["training_data"]
    assert cfg["w_comp"] == 0.2 and 0.0 < cfg["threshold"] < 1.0 and cfg["trees"] == 2500


def test_canary_scores_are_reproduced_from_stored_vectors(canary):
    m = BioToxModel.load(MODEL)
    seqs = [str(s) for s in canary["seqs"]]
    assert len(seqs) == 10 and canary["E"].shape == (10, 1280)
    s_comp = m.comp.score(comp_feat(seqs))
    s_esm = m.forest.score(canary["E"])
    b = blend(s_comp, s_esm, m.grid_comp, m.grid_esm, m.config["w_comp"])
    assert np.allclose(s_comp, canary["comp"], atol=1e-7, rtol=0)
    assert np.allclose(s_esm, canary["esm"], atol=1e-7, rtol=0)
    assert np.allclose(b, canary["blend"], atol=1e-7, rtol=0)
    assert list(b >= m.config["threshold"]) == list(canary["flag"])
    assert np.all((b >= 0) & (b <= 1))
    cyto = m.cytotoxicity_scores(seqs, canary["E"])
    assert np.allclose(cyto, canary["cyto"], atol=1e-7, rtol=0) and np.all((cyto >= 0) & (cyto <= 1))


def test_score_api_with_a_lookup_embedder_matches_the_canary(canary):
    seqs = [str(s) for s in canary["seqs"]]
    table = dict(zip(seqs, canary["E"]))
    m = BioToxModel.load(MODEL, embed=lambda ss: np.stack([table[s] for s in ss]))
    res = m.score(seqs + ["XXXXXXXX", "ACD"])
    assert [r["score"] for r in res[:10]] == pytest.approx(list(canary["blend"]), abs=1e-7)
    assert [r["flag"] for r in res[:10]] == list(canary["flag"])
    assert [r["cytotoxicity_score"] for r in res[:10]] == pytest.approx(list(canary["cyto"]), abs=1e-7)
    assert "error" in res[10] and "error" in res[11] and "score" not in res[10]       # invalid input never gets a score


def test_a_score_does_not_depend_on_the_batch(canary):
    seqs = [str(s) for s in canary["seqs"]]
    table = dict(zip(seqs, canary["E"]))
    m = BioToxModel.load(MODEL, embed=lambda ss: np.stack([table[s] for s in ss]))
    alone = [m.score([s])[0]["score"] for s in seqs[:3]]
    together = [r["score"] for r in m.score(seqs)[:3]]
    assert alone == pytest.approx(together, abs=1e-12)        # equal up to float rounding of the matrix product


def test_the_forest_and_head_load_on_their_own():
    assert FlatForest.load(os.path.join(MODEL, "esm_forest.npz")).n_features == 1280
    assert LogisticHead.load(os.path.join(MODEL, "comp_head.npz")).coef.shape == (26,)
    g = np.load(os.path.join(MODEL, "grids.npz"), allow_pickle=False)
    assert g["grid_comp"].shape == g["grid_esm"].shape == (999,)
    assert np.all(np.diff(g["grid_comp"]) >= 0) and np.all(np.diff(g["grid_esm"]) >= 0)
    assert g["grid_cyto"].shape == (999,) and np.all(np.diff(g["grid_cyto"]) >= 0)
    assert LogisticHead.load(os.path.join(MODEL, "cyto_head.npz")).coef.shape == (1280,)
