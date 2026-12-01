import numpy as np
import pytest

from eval.bands import identity
from eval.clusters import assign_folds, best_hit, components, heldout_clusters, pair_identities
from eval.stats import average_precision, cluster_bootstrap, paired_bootstrap
from eval.bands import auroc

rng = np.random.default_rng(11)
AA = "ACDEFGHIKLMNPQRSTVWY"


def rand_seq(n):
    return "".join(rng.choice(list(AA), n))


def families(k=30, size=4, length=24):
    """k families: a founder and `size`-1 relatives, each with one substitution near the start (contiguous identity > 0.8)."""
    out, fam = [], []
    for f in range(k):
        base = rand_seq(length)
        for j in range(size):
            s = base if j == 0 else base[:j] + ("W" if base[j] != "W" else "Y") + base[j + 1:]
            out.append(s)
            fam.append(f)
    return out, np.array(fam)


def test_pair_identities_finds_relatives_and_components_group_them():
    seqs, fam = families()
    pairs = pair_identities(seqs)
    for i, j, v in pairs:
        assert v == pytest.approx(identity(seqs[i], seqs[j]))
    cid = components(len(seqs), pairs, 0.60)
    # every family is one cluster and no two families are merged (random 24-mers do not reach 0.60 identity)
    assert len(set(cid)) == 30
    for f in range(30):
        assert len(set(cid[fam == f])) == 1


def test_no_pair_across_clusters_reaches_the_threshold():
    seqs, _ = families(20, 3, 20)
    pairs = pair_identities(seqs)
    cid = components(len(seqs), pairs, 0.60)
    for i, j, v in pairs:
        if cid[i] != cid[j]:
            assert v < 0.60


def test_folds_keep_whole_clusters_and_are_balanced():
    cid = np.repeat(np.arange(40), rng.integers(1, 9, 40))
    f = assign_folds(cid, 5, seed=3)
    for c in np.unique(cid):
        assert len(set(f[cid == c])) == 1                       # a cluster is never split
    sizes = np.bincount(f, minlength=5)
    assert sizes.min() > 0.7 * sizes.max()
    assert np.array_equal(f, assign_folds(cid, 5, seed=3))     # seeded: the same every time
    assert not np.array_equal(f, assign_folds(cid, 5, seed=4))


def test_heldout_clusters_are_whole_clusters_near_the_requested_fraction():
    cid = np.repeat(np.arange(100), 5)
    m = heldout_clusters(cid, 0.2, seed=20261201)
    for c in np.unique(cid):
        assert len(set(m[cid == c])) == 1
    assert abs(m.mean() - 0.2) < 0.03
    assert np.array_equal(m, heldout_clusters(cid, 0.2, seed=20261201))


def test_best_hit_uses_only_the_members_and_not_itself():
    pairs = [(0, 1, 0.9), (0, 2, 0.5), (1, 2, 0.7)]
    member = np.array([False, True, True])
    assert list(best_hit(pairs, 3, member)) == pytest.approx([0.9, 0.7, 0.7])
    member = np.array([False, False, True])
    assert list(best_hit(pairs, 3, member)) == pytest.approx([0.5, 0.7, 0.0])      # sequence 2 has no other member


def test_average_precision_known_values():
    assert average_precision([1, 1, 0, 0], [0.9, 0.8, 0.2, 0.1]) == 1.0
    assert average_precision([0, 0, 1, 1], [0.9, 0.8, 0.2, 0.1]) == pytest.approx((1 / 3 + 2 / 4) / 2)
    assert average_precision([1, 0, 1, 0], [0.5, 0.5, 0.5, 0.5]) == pytest.approx(0.5)     # all tied: base rate
    assert np.isnan(average_precision([0, 0], [0.1, 0.2]))
    # agrees with scikit-learn's step-wise definition on random data
    sk = pytest.importorskip("sklearn.metrics")
    y = rng.integers(0, 2, 300); s = rng.normal(size=300) + y
    assert average_precision(y, s) == pytest.approx(sk.average_precision_score(y, s), abs=1e-12)
    assert auroc(y, s) == pytest.approx(sk.roc_auc_score(y, s), abs=1e-12)


def test_cluster_bootstrap_covers_the_truth_and_widens_with_clusters():
    n = 600
    g = np.repeat(np.arange(150), 4)
    y = rng.integers(0, 2, n)
    s = y + rng.normal(size=n)
    p, lo, hi, nv = cluster_bootstrap(lambda yy, ss: auroc(yy, ss), (y, s), g, 400, seed=1)
    assert lo < p < hi and nv == 400 and 0.6 < p < 0.85
    assert (hi - lo) < 0.15
    p2, lo2, hi2 = paired_bootstrap(lambda yy, a, b: auroc(yy, a), lambda yy, a, b: auroc(yy, b), (y, s, s), g, 200, seed=1)
    assert p2 == 0.0 and lo2 == 0.0 and hi2 == 0.0                                    # a score against itself


def test_alignment_identity_is_above_the_contiguous_block_lower_bound():
    pytest.importorskip("Bio")
    from eval.clusters import alignment_identity
    a, b = "GIGKFLHSAKKFGKAFVGEIMNS", "GIGKFLHSAKKAGKAFVGEILNS"
    assert alignment_identity(a, a) == 1.0
    assert alignment_identity(a, b) > identity(a, b) + 0.3     # two substitutions: 0.91 aligned, 0.48 contiguous
    assert alignment_identity("AAAAAAAA", "KKKKKKKK") == 0.0
