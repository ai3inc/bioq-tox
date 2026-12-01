"""Splits: MMseqs2 clusters at 30% identity, fold by cluster, and the time split.

  cluster   mmseqs cluster --min-seq-id 0.30 -c 0.8 --cov-mode 0 -s 7.5   over EVERYTHING (matched sample, post-cutoff entries, background)
  fold      sha256(seed:cluster representative) -> train 70% / validation 15% / cluster-test 15%, so a whole cluster lands in one fold
  time      entries created up to 2022-12-31 are the training/validation pool; entries created from 2023-01-01 are the time test

Protocol: ONE model per scoring rule, trained on  period=pre & fold=train, selected on  period=pre & fold=val,  and tested on two
sets that were not touched before the final run: the time test (every post-cutoff entry) and the cluster test (period=pre & fold=test).
"""
from __future__ import annotations

import hashlib
import os

from .homology import mmseqs_bin, run, write_fasta

CLUSTER_ARGS = ("--min-seq-id", "0.30", "-c", "0.8", "--cov-mode", "0", "-s", "7.5")
FOLDS = (("train", 0.70), ("val", 0.85), ("test", 1.0))


def cluster(items, workdir: str, mmseqs=None, threads: int = 8) -> dict:
    """items: list of (accession, sequence). Returns {accession: representative accession}."""
    mm = mmseqs_bin(mmseqs)
    os.makedirs(workdir, exist_ok=True)
    fa = os.path.join(workdir, "all.fasta")
    write_fasta(items, fa)
    run([mm, "easy-cluster", fa, os.path.join(workdir, "clu"), os.path.join(workdir, "tmp"), *CLUSTER_ARGS, "--threads", str(threads), "-v", "1"])
    out = {}
    with open(os.path.join(workdir, "clu_cluster.tsv")) as f:
        for ln in f:
            rep, mem = ln.rstrip("\n").split("\t")
            out[mem] = rep
    if len(out) != len(items):
        raise RuntimeError(f"cluster file covers {len(out)} of {len(items)} sequences")
    return out


def fold_of(rep: str, seed: int) -> str:
    u = int(hashlib.sha256(f"{seed}:{rep}".encode()).hexdigest()[:12], 16) / float(16 ** 12)
    for name, hi in FOLDS:
        if u < hi:
            return name
    return FOLDS[-1][0]


def assign(rows, clusters: dict, seed: int):
    """Adds `cluster` and `fold` to each row (a dict with `accession`). Returns the rows."""
    for r in rows:
        r["cluster"] = clusters[r["accession"]]
        r["fold"] = fold_of(r["cluster"], seed)
    return rows


def protocol_sets(matched, natural_post, background):
    """The five sets of the protocol, from rows that carry period / fold. Rows are dicts; membership is by accession."""
    train = [r for r in matched if r["period"] == "pre" and r["fold"] == "train"]
    val = [r for r in matched if r["period"] == "pre" and r["fold"] == "val"]
    test_c = [r for r in matched if r["period"] == "pre" and r["fold"] == "test"]
    matched_acc = {r["accession"] for r in matched}
    test_t = [dict(r, matched=int(r["accession"] in matched_acc)) for r in natural_post]
    return {"train": train, "val": val, "test_cluster": test_c, "test_time": test_t, "background": list(background)}
