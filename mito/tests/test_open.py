"""Tests of the open package that need no data: standardisation, tanimoto, forest export, evaluation kit. Run: pytest tests/"""
import os, sys, tempfile
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from stox_own import chem, evalkit as E, predict as P


def test_standardise_rules():
    m, smi, ik = chem.standardise("[Na+].CC(=O)[O-]")
    assert m is not None and smi == "CC(=O)O"                      # largest organic fragment, neutralised
    for bad, why in (("[Na+].[Cl-]", "no_carbon"), ("not a smiles", "unparsable"), ("C", "too_small"), ("[Fe]C(=O)O", "element_not_covered")):
        assert chem.standardise(bad)[0] is None and chem.standardise(bad)[1] == why, bad
    a, b = chem.standardise("C[C@H](N)C(=O)O")[2], chem.standardise("C[C@@H](N)C(=O)O")[2]
    assert a == b                                                   # stereo removed: enantiomers share a key


def test_tanimoto_identity_and_symmetry():
    ms = [chem.standardise(s)[0] for s in ("CCO", "CCCO", "c1ccccc1O", "CC(=O)Oc1ccccc1C(=O)O")]
    B = np.stack([chem.bit_fp(m) for m in ms])
    S = chem.tanimoto_matrix(B, B)
    assert np.allclose(np.diag(S), 1.0) and np.allclose(S, S.T)
    q = chem.pack(B[:1])[0]
    assert np.allclose(chem.tanimoto_to(q, chem.pack(B)), S[0], atol=1e-6)


def test_auroc_and_bands():
    y = np.array([0, 0, 1, 1]); s = np.array([0.1, 0.4, 0.35, 0.8])
    assert abs(E.auroc(y, s) - 0.75) < 1e-9
    assert list(E.band_index(np.array([0.1, 0.4, 0.59, 0.6, 0.79, 0.8, 1.0]))) == [0, 1, 1, 2, 2, 3, 3]


def test_butina_groups_similar_molecules():
    smi = ["CCCCCC", "CCCCCCC", "CCCCCCCC", "c1ccccc1", "c1ccccc1C", "c1ccccc1CC", "OC(=O)C1CC1N"]
    B = np.stack([chem.bit_fp(chem.standardise(s)[0]) for s in smi])
    g = E.butina(B, 0.5)
    assert len(set(g)) <= len(smi) and g[0] == g[1]


def test_forest_export_matches_sklearn():
    from sklearn.ensemble import RandomForestClassifier
    rng = np.random.default_rng(0)
    X = rng.normal(size=(300, 12)).astype(np.float32); y = (X[:, 0] + 0.5 * X[:, 3] + rng.normal(scale=0.3, size=300) > 0).astype(int)
    rf = RandomForestClassifier(n_estimators=25, min_samples_leaf=2, random_state=0).fit(X, y)
    arr = P.forest_from_sklearn(rf)
    assert np.max(np.abs(P.forest_predict(X, arr) - rf.predict_proba(X)[:, 1])) < 1e-6


def test_platt_roundtrip():
    rng = np.random.default_rng(1)
    raw = rng.uniform(0.01, 0.99, 2000); y = (rng.uniform(size=2000) < raw).astype(int)
    ab = E.platt_fit(raw, y)
    p = E.platt_apply(raw, ab)
    assert abs(p.mean() - y.mean()) < 0.03


def test_call_thresholds_follow_the_stated_rule():
    rng = np.random.default_rng(2)
    p = np.concatenate([rng.beta(2, 8, 900), rng.beta(6, 3, 300)]); y = np.concatenate([np.zeros(900), np.ones(300)]).astype(int)
    t_clear, t_flag = E.call_thresholds(p, y)
    assert abs((p[y == 0] >= t_flag).mean() - 0.10) < 0.01
    assert t_clear is None or abs((p[y == 1] <= t_clear).mean() - 0.10) < 0.01


def test_vendored_service_copy_is_identical_when_present():
    here = os.path.dirname(os.path.abspath(__file__))
    vend = os.path.join(here, "..", "..", "stox_own", "stox")
    if not os.path.isdir(vend):
        return                                                       # the open repository alone has no service directory
    for f in os.listdir(vend):
        if f.endswith(".py"):
            assert open(os.path.join(vend, f)).read() == open(os.path.join(here, "..", "stox_own", f)).read(), f
