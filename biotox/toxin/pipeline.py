"""Stage runner for the protein toxin-likeness recipe. One work directory holds every intermediate file; each stage reads what the earlier stages wrote.

    python -m biotox.toxin.pipeline build-data --raw swissprot_reviewed.tsv.gz --out DATA            UniProt -> dataset.tsv, natural_post.tsv, background.tsv
    python -m biotox.toxin.pipeline split  --data DATA --work WORK --mmseqs mmseqs                    clusters, folds, protocol sets, MMseqs2 hits to the training set
    python -m biotox.toxin.pipeline embed  --data DATA --work WORK                                    ESM-2 650M embeddings of every sequence (needs a GPU for speed)

Later stages (validation, final test, deployment fit) are in `biotox.toxin.experiment`.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys

import numpy as np

from . import data as D
from . import homology as H
from . import splits as S

CLUSTER_SEED = 20261201


def load_tables(data_dir):
    matched = D.read_dataset(os.path.join(data_dir, "dataset.tsv"))
    natural = D.read_dataset(os.path.join(data_dir, "natural_post.tsv"))
    background = D.read_dataset(os.path.join(data_dir, "background.tsv"))
    return matched, natural, background


def unique_rows(*tables):
    seen, out = set(), []
    for t in tables:
        for r in t:
            if r["accession"] not in seen:
                seen.add(r["accession"]); out.append(r)
    return sorted(out, key=lambda r: r["accession"])


def cmd_split(a):
    os.makedirs(a.work, exist_ok=True)
    matched, natural, background = load_tables(a.data)
    allrows = unique_rows(matched, natural, background)
    clusters = S.cluster([(r["accession"], r["seq"]) for r in allrows], os.path.join(a.work, "cluster"), a.mmseqs, a.threads)
    S.assign(allrows, clusters, CLUSTER_SEED)
    with open(os.path.join(a.work, "split.tsv"), "w") as f:
        f.write("accession\tcluster\tfold\n")
        for r in allrows:
            f.write(f"{r['accession']}\t{r['cluster']}\t{r['fold']}\n")
    by = {r["accession"]: r for r in allrows}
    for t in (matched, natural, background):
        for r in t:
            r["cluster"], r["fold"] = by[r["accession"]]["cluster"], by[r["accession"]]["fold"]
    sets = S.protocol_sets(matched, natural, background)
    summary = {k: {"n": len(v), "positives": sum(r["label"] for r in v)} for k, v in sets.items()}
    summary["clusters"] = len(set(clusters.values()))
    json.dump(summary, open(os.path.join(a.work, "split_summary.json"), "w"), indent=1)
    print(json.dumps(summary, indent=1))
    # MMseqs2 search of every non-training sequence against the training set (both labels): novelty bands, homology arm, 1-NN baseline
    train = sets["train"]
    label_of = {r["accession"]: r["label"] for r in train}
    db = H.ReferenceDB_from(train, os.path.join(a.work, "traindb"), a.mmseqs, a.threads)
    queries = unique_rows(sets["val"], sets["test_cluster"], sets["test_time"], sets["background"])
    hits = db.search([(r["accession"], r["seq"]) for r in queries])
    best = H.best_per_label(hits, [r["accession"] for r in queries], label_of)
    json.dump({q: {k: (None if v is None else {x: v[x] for x in ("target", "fident", "qcov", "ident_q", "evalue", "bits")}) for k, v in b.items()}
               for q, b in best.items()}, open(os.path.join(a.work, "best_hits_train.json"), "w"))
    print("searched", len(queries), "queries")


def cmd_embed(a):
    from .embed import ProteinEmbedder, embed_to_file
    matched, natural, background = load_tables(a.data)
    allrows = unique_rows(matched, natural, background)
    with open(os.path.join(a.work, "embedded_accessions.txt"), "w") as f:
        f.write("\n".join(r["accession"] for r in allrows))
    from ..esm import ESM_MODEL
    emb = ProteinEmbedder(model=a.esm_dir or ESM_MODEL, token_budget=a.token_budget)
    E = embed_to_file([r["seq"] for r in allrows], os.path.join(a.work, "embeddings.npy"), emb)
    print("embeddings", E.shape, E.dtype)


def cmd_probes(a):
    import numpy as np
    from . import probes as P
    from .embed import ProteinEmbedder, embed_to_file
    from ..esm import ESM_MODEL
    _, _, background = load_tables(a.data)
    sets = P.make(background)
    rows = [(f"probe_{k}_{i}", s, k) for k, v in sets.items() for i, s in enumerate(v)]
    with open(os.path.join(a.work, "probes.tsv"), "w") as f:
        f.write("id\tkind\tseq\n")
        for i, s, k in rows:
            f.write(f"{i}\t{k}\t{s}\n")
    emb = ProteinEmbedder(model=a.esm_dir or ESM_MODEL)
    E = embed_to_file([s for _, s, _ in rows], os.path.join(a.work, "probes_embeddings.npy"), emb)
    print("probe embeddings", E.shape)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="biotox.toxin.pipeline")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("build-data"); p.add_argument("--raw", required=True); p.add_argument("--out", required=True)
    p = sub.add_parser("split"); p.add_argument("--data", required=True); p.add_argument("--work", required=True)
    p.add_argument("--mmseqs", default=None); p.add_argument("--threads", type=int, default=8)
    p = sub.add_parser("probes"); p.add_argument("--data", required=True); p.add_argument("--work", required=True)
    p.add_argument("--esm-dir", default=None)
    p = sub.add_parser("embed"); p.add_argument("--data", required=True); p.add_argument("--work", required=True)
    p.add_argument("--token-budget", type=int, default=24000); p.add_argument("--esm-dir", default=None, help="a local copy of the pinned ESM-2 files (verified by hash)")
    a = ap.parse_args(argv)
    if a.cmd == "build-data":
        prov = D.build(a.raw, a.out); print(json.dumps(prov["selection"], indent=1)[:2000])
    elif a.cmd == "split":
        cmd_split(a)
    elif a.cmd == "embed":
        cmd_embed(a)
    elif a.cmd == "probes":
        cmd_probes(a)


if __name__ == "__main__":
    main()
