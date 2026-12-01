"""Identity graph, clusters and folds for an evaluation that separates sequences by how related they are. Pure NumPy.

Identity is `eval.bands.identity` (twice the longest common contiguous block over the summed lengths, first 120 residues).
Clusters are the connected components of "identity >= threshold" (single linkage), so NO pair of sequences in two
different clusters reaches the threshold: a cluster-grouped split cannot leak a close relative from train to test.
(The contiguous-block identity is a lower bound of an alignment identity: two peptides it calls 0.55 can align at 0.7.
`alignment_identity` below is a stricter, Biopython-based check for the supplementary analyses.)
"""
from __future__ import annotations

import numpy as np

from .bands import identity, kmers

MIN_SHARE = 0.30     # a pair is compared only when it shares this fraction of the query's 4-mers (as in eval.bands)


def pair_identities(seqs, min_share: float = MIN_SHARE):
    """All unordered pairs (i, j, identity) that pass the 4-mer filter. Lossless for identity >= 0.60 between sequences of
    7 or more residues (a block of m residues shares m-3 4-mers)."""
    ks = [kmers(s) for s in seqs]
    idx: dict = {}
    for i, k in enumerate(ks):
        for x in k:
            idx.setdefault(x, []).append(i)
    out = []
    for i, k in enumerate(ks):
        if not k:
            continue
        need = min_share * max(1, len(k))
        cnt: dict = {}
        for x in k:
            for j in idx.get(x, ()):
                if j > i:
                    cnt[j] = cnt.get(j, 0) + 1
        for j, c in cnt.items():
            kj = ks[j]
            if c >= need or c >= min_share * max(1, len(kj)):
                out.append((i, j, identity(seqs[i], seqs[j])))
    return out


def components(n: int, pairs, threshold: float = 0.60):
    """Connected components of the graph with an edge wherever identity >= threshold. Returns an int array of cluster ids."""
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    for i, j, v in pairs:
        if v >= threshold:
            ri, rj = find(i), find(j)
            if ri != rj:
                parent[ri] = rj
    roots = {}
    return np.array([roots.setdefault(find(i), len(roots)) for i in range(n)], int)


def assign_folds(cluster_ids, k: int, seed: int):
    """Whole clusters to k folds, balanced by size (largest cluster first into the lightest fold, seeded tie-breaks)."""
    cid = np.asarray(cluster_ids)
    rng = np.random.default_rng(seed)
    uniq, counts = np.unique(cid, return_counts=True)
    order = np.lexsort((rng.random(len(uniq)), -counts))
    load = np.zeros(k)
    fold_of = {}
    for u in uniq[order]:
        f = int(np.argmin(load + rng.random(k) * 1e-6))
        fold_of[u] = f
        load[f] += counts[np.searchsorted(uniq, u)]
    return np.array([fold_of[c] for c in cid], int)


def heldout_clusters(cluster_ids, fraction: float, seed: int):
    """A boolean mask: whole clusters, about `fraction` of the sequences, drawn with a seed. Decide it before any fitting."""
    cid = np.asarray(cluster_ids)
    uniq = np.unique(cid)
    rng = np.random.default_rng(seed)
    perm = rng.permutation(uniq)
    sizes = {u: int((cid == u).sum()) for u in uniq}
    want, got, chosen = fraction * len(cid), 0, []
    for u in perm:
        if got >= want:
            break
        chosen.append(u)
        got += sizes[u]
    return np.isin(cid, chosen)


def best_hit(pairs, n: int, member_mask):
    """For each sequence, the highest identity to any sequence in `member_mask` (itself excluded): one number per sequence."""
    member = np.asarray(member_mask, bool)
    best = np.zeros(n)
    for i, j, v in pairs:
        if member[j] and v > best[i]:
            best[i] = v
        if member[i] and v > best[j]:
            best[j] = v
    return best


_ALIGNER = None


def _aligner():
    global _ALIGNER
    if _ALIGNER is None:
        from Bio import Align
        from Bio.Align import substitution_matrices
        al = Align.PairwiseAligner()
        al.mode = "local"
        al.substitution_matrix = substitution_matrices.load("BLOSUM62")
        al.open_gap_score, al.extend_gap_score = -11, -1
        _ALIGNER = al
    return _ALIGNER


def alignment_identity(a: str, b: str, min_score: float = 10.0) -> float:
    """Identity of the best BLOSUM62 local alignment (gap open -11, extend -1): identical aligned positions over the
    shorter sequence's length; 0 when no local alignment scores at least `min_score`. Needs Biopython (supplementary
    check only; the model and the main evaluation do not use it)."""
    al = _aligner()
    if al.score(a, b) < min_score:
        return 0.0
    aln = al.align(a, b)[0]
    ident = 0
    for (a0, a1), (b0, b1) in zip(*aln.aligned):
        ident += sum(x == y for x, y in zip(a[a0:a1], b[b0:b1]))
    return ident / min(len(a), len(b))
