"""The released BioQ-Mito weights (weights/mito_membrane_potential) load, match the hashes recorded in their metadata, and reproduce the stored
canary probabilities. Needs RDKit and LightGBM (pip install -e ".[serve,test]"). Run: pytest tests/test_released_weights.py"""
import json, os, sys
import numpy as np
import pytest
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")
sys.path.insert(0, ROOT)
W = os.path.join(ROOT, "weights", "mito_membrane_potential")
pytestmark = pytest.mark.skipif(not os.path.isdir(W), reason="weights/mito_membrane_potential is not present in this checkout")
lgb = pytest.importorskip("lightgbm")
from stox_own import chem, predict as P


def _meta():
    return json.load(open(os.path.join(W, "meta.json")))


def test_files_match_recorded_hashes():
    for name, h in _meta()["files"].items():
        assert P.sha256_file(os.path.join(W, name)) == h, name


def test_canary_probabilities_are_reproduced():
    b = P.Bundle(W)
    for c in _meta()["canary"]:
        mol, why, ik = chem.standardise(c["smiles"])
        assert mol is not None, (c["smiles"], why)
        C, B, D = chem.featurise([mol], b.names)
        p = float(b.calibrate(b.raw(C, D))[0])
        assert abs(p - c["p"]) < 5e-4, (c["smiles"], p, c["p"])


def test_a_compound_in_the_training_set_is_its_own_nearest_neighbour():
    b = P.Bundle(W)
    mol = chem.standardise(_meta()["canary"][0]["smiles"])[0]
    C, B, D = chem.featurise([mol], b.names)
    assert b.max_tanimoto(B[0]) > 0.999
