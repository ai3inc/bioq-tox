import json
import numpy as np
import pytest

from biotox import BioToxModel, FlatForest, LogisticHead, apply_grid, blend, comp_feat, flatten_forests, quantile_grid, valid_sequence
from biotox.esm import pool_mean_excluding_special
from biotox.train import train
from eval.bands import band_of, band_report, identity, spearman, auroc

rng = np.random.default_rng(7)
AA = "ACDEFGHIKLMNPQRSTVWY"


def rand_seq(n=None):
    return "".join(rng.choice(list(AA), n or int(rng.integers(8, 40))))


def fake_embed(seqs):
    """Deterministic 24-d stand-in for ESM: no torch, same shape contract."""
    out = np.zeros((len(seqs), 24), np.float32)
    for i, s in enumerate(seqs):
        r = np.random.default_rng(int.from_bytes(s.encode()[:8].ljust(8, b"_"), "little") % (2 ** 32))
        out[i] = r.normal(size=24) + comp_feat([s])[0, :24] * 3
    return out


def test_composition_features():
    x = comp_feat(["KKLLAAGG"])[0]
    assert x.shape == (26,)
    assert abs(x[:20].sum() - 1.0) < 1e-6                      # the 20 frequencies sum to one
    assert abs(x[AA.index("K")] - 0.25) < 1e-6
    # the six summaries, in order: length/100, K+R, D+E, hydrophobic (AVILMFWY), C, P
    assert np.allclose(x[20:], [0.08, 0.25, 0.0, 0.5, 0.0, 0.0], atol=1e-6)


@pytest.mark.parametrize("s,ok", [("GIGAVLKVLTTGLPALISWIKRKRQQ", True), ("ACDE", False), ("acdefg", False), ("ACDEFGX", False), ("A" * 201, False), ("ACDE\n", False)])
def test_valid_sequence(s, ok):
    assert valid_sequence(s) is ok


def test_pooling_excludes_start_and_end_tokens():
    # tokens: CLS, r1, r2, r3, EOS, pad
    h = np.zeros((1, 6, 2), np.float32)
    h[0, 0] = [100, 100]; h[0, 4] = [-100, -100]; h[0, 5] = [55, 55]
    h[0, 1] = [1, 0]; h[0, 2] = [2, 0]; h[0, 3] = [3, 0]
    mask = np.array([[1, 1, 1, 1, 1, 0]])
    v = pool_mean_excluding_special(h, mask)[0]
    assert np.allclose(v, [2.0, 0.0])                       # mean of the three residues only
    naive = (h * mask[..., None]).sum(1) / mask.sum(1, keepdims=True)
    assert not np.allclose(naive[0], v)                     # the naive mean is a different vector


def test_pooling_batch_with_padding_equals_alone():
    h = rng.normal(size=(2, 7, 3)).astype(np.float32)
    mask = np.array([[1, 1, 1, 1, 1, 0, 0], [1, 1, 1, 1, 1, 1, 1]])
    both = pool_mean_excluding_special(h, mask)
    alone = pool_mean_excluding_special(h[:1, :5], mask[:1, :5])
    assert np.allclose(both[0], alone[0], atol=1e-6)


def test_flat_forest_equals_sklearn_forest_average():
    from sklearn.ensemble import RandomForestClassifier
    X = rng.normal(size=(300, 12)).astype(np.float32); y = (X[:, 0] + 0.5 * X[:, 3] + rng.normal(size=300) * 0.4 > 0).astype(int)
    rfs = [RandomForestClassifier(n_estimators=40, min_samples_leaf=3, class_weight="balanced", random_state=s).fit(X, y) for s in (1, 2, 3)]
    ff = FlatForest(flatten_forests(rfs))
    Xt = rng.normal(size=(120, 12)).astype(np.float32)
    want = np.mean([rf.predict_proba(Xt)[:, 1] for rf in rfs], axis=0)
    assert np.max(np.abs(ff.score(Xt) - want)) < 1e-5       # 3 forests flattened = the average of their probabilities


def test_flat_forest_rejects_wrong_width(tmp_path):
    from sklearn.ensemble import RandomForestClassifier
    X = rng.normal(size=(60, 5)); y = (X[:, 0] > 0).astype(int)
    ff = FlatForest(flatten_forests([RandomForestClassifier(n_estimators=5, random_state=0).fit(X, y)]))
    with pytest.raises(ValueError):
        ff.score(rng.normal(size=(3, 6)))
    ff.save(tmp_path / "f.npz")
    assert np.allclose(FlatForest.load(tmp_path / "f.npz").score(X[:10]), ff.score(X[:10]))


def test_npz_files_hold_no_pickles(tmp_path):
    h = LogisticHead(np.zeros(3), np.ones(3), np.ones(3), np.zeros(1)); h.save(tmp_path / "h.npz")
    with np.load(tmp_path / "h.npz", allow_pickle=False) as z:   # would raise if any array were an object (pickled) array
        assert all(z[k].dtype != object for k in z.files)


def test_blend_is_independent_of_the_batch():
    g1, g2 = quantile_grid(rng.normal(size=500)), quantile_grid(rng.normal(2, 1, size=500))
    a, b = rng.normal(size=50), rng.normal(2, 1, size=50)
    together = blend(a, b, g1, g2)
    for i in (0, 17, 49):
        assert abs(blend(a[i:i + 1], b[i:i + 1], g1, g2)[0] - together[i]) == 0.0   # a score is a property of the sequence


def test_grid_is_monotone_and_clamped():
    g = quantile_grid(rng.normal(size=400))
    assert np.all(np.diff(g) >= 0)
    assert apply_grid(g, np.array([-1e9]))[0] == 0.0 and apply_grid(g, np.array([1e9]))[0] == 1.0


def test_train_save_load_score_roundtrip(tmp_path):
    pos = ["K" * 3 + rand_seq(12) + "WW" for _ in range(60)]; neg = ["D" + rand_seq(12) + "EE" for _ in range(60)]
    seqs, y = pos + neg, np.array([1] * 60 + [0] * 60)
    ref = [rand_seq() for _ in range(120)]
    m = train(seqs, y, np.ones(len(seqs)), ref, fake_embed, str(tmp_path / "m"), trees=20, seeds=(1, 2))
    m2 = BioToxModel.load(str(tmp_path / "m"), embed=fake_embed)
    q = pos[:3] + neg[:3] + ["XX", "ACDE"]
    r1, r2 = m.score(q), m2.score(q)
    assert [x.get("score") for x in r1] == [x.get("score") for x in r2]          # save/load changes nothing
    assert "error" in r1[6] and "error" in r1[7] and "score" not in r1[6]       # invalid input never gets a score
    assert all(0.0 <= x["score"] <= 1.0 for x in r1[:6])
    flagged = np.mean([x["flag"] for x in m.score(ref)])
    assert abs(flagged - 0.1963) < 0.03                                           # the cut reproduces the flag rate on the reference
    assert json.load(open(tmp_path / "m" / "config.json"))["esm_revision"] == "08e4846e537177426273712802403f7ba8261b6c"


def test_train_refuses_a_reference_that_contains_training_rows():
    seqs = [rand_seq(12) for _ in range(40)]
    with pytest.raises(ValueError):
        train(seqs, np.array([0, 1] * 20), np.ones(40), seqs + [rand_seq(12) for _ in range(60)], fake_embed, None, trees=5, seeds=(1,))


def test_identity_and_bands():
    assert identity("ACDEFGHIK", "ACDEFGHIK") == 1.0
    assert identity("AAAAAAAAAA", "CCCCCCCCCC") == 0.0
    assert [band_of(v) for v in (0.1, 0.59, 0.6, 0.98, 0.99, 1.0)] == [0, 0, 1, 1, 2, 2]
    train_seqs = [rand_seq(30) for _ in range(40)]
    test_seqs = train_seqs[:10] + [rand_seq(30) for _ in range(30)]
    truth = rng.normal(size=40); scores = truth + rng.normal(size=40) * 0.2
    rep = band_report(train_seqs, test_seqs, scores, truth)
    assert rep["in training (>=0.99)"]["n"] >= 10 and rep["all"]["n"] == 40 and rep["all"]["stat"] > 0.8


def test_rank_statistics():
    a = np.arange(10.0)
    assert spearman(a, a) == 1.0 and spearman(a, -a) == -1.0
    y = np.array([0, 0, 0, 1, 1, 1]); assert auroc(y, [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]) == 1.0 and auroc(y, [0.6, 0.5, 0.4, 0.3, 0.2, 0.1]) == 0.0
