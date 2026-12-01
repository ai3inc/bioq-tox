#!/usr/bin/env python
"""Build and evaluate the DBAASP-only BioTox model (what produced `models/biotox-dbaasp-v1`).

Inputs (none of them ships with this repository):
  --train      TSV from `biotox prepare-dbaasp` (seq, label, weight); with --task cytotoxicity, the --cyto-train table
  --reference  one sequence per line, none of them in --train (also from `biotox prepare-dbaasp`)
  --emb        .npz from `scripts/embed_cache.py` covering every sequence in the two files above
  --work       a directory for the intermediate files and the report

Stages (each writes to --work, so a later stage can be repeated without refitting the earlier ones):
  split     identity graph of the training sequences, single-linkage clusters at 0.60, a held-out set of whole clusters
            (20%, seed 20261201) fixed BEFORE any fitting, five cluster-grouped folds and five random folds on the rest
  predict   fit the recipe in every fold and score the test rows (+ the three trivial baselines); fit on the 80% and score
            the held-out clusters once
  report    AUROC and average precision with cluster-bootstrap CIs, pooled and by identity band; writes report.json
  final     fit on ALL rows and write the model directory (--release)
No hyper-parameter is tuned on any evaluation set: the recipe of biotox/train.py is used as is.

--task cytotoxicity runs the same stages for the human-cell cytotoxicity head (logistic regression on the ESM-2 vectors);
its `final` stage adds `cyto_head.npz` and `grid_cyto` to the model directory written by the hemolysis `final` stage.
Its reference population is every DBAASP sequence (the hemolysis training rows and the reference file) that is not a
cytotoxicity training row.
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from biotox.features import comp_feat                                  # noqa: E402
from biotox.heads import blend                                         # noqa: E402
from biotox.model import BioToxModel                                   # noqa: E402
from biotox.train import SEEDS, read_reference, read_training, train, train_cytotoxicity   # noqa: E402
from eval.bands import auroc                                           # noqa: E402
from eval.clusters import assign_folds, best_hit, components, heldout_clusters, pair_identities   # noqa: E402
from eval.stats import average_precision, cluster_bootstrap            # noqa: E402

SEED = 20261201
K = 5
HELDOUT_FRACTION = 0.20
EDGES = (0.60, 0.99)
BAND_NAMES = ("new (<0.60)", "related (0.60-0.99)", "in training (>=0.99)")


def load_embeddings(path):
    z = np.load(path, allow_pickle=False)
    return {str(s): v for s, v in zip(z["seqs"], z["E"])}


def lookup_embedder(table):
    def embed(seqs):
        return np.stack([table[s] for s in seqs]).astype(np.float32)
    return embed


def stage_split(a):
    seqs, y, w = read_training(a.train)
    t0 = time.time()
    pairs = pair_identities(seqs)
    cid = components(len(seqs), pairs, 0.60)
    held = heldout_clusters(cid, HELDOUT_FRACTION, SEED)
    dev = np.where(~held)[0]
    grouped = np.full(len(seqs), -1)
    grouped[dev] = assign_folds(cid[dev], K, SEED)
    from sklearn.model_selection import StratifiedKFold
    rand = np.full(len(seqs), -1)
    for f, (_, te) in enumerate(StratifiedKFold(K, shuffle=True, random_state=SEED).split(dev, y[dev])):
        rand[dev[te]] = f
    np.savez(os.path.join(a.work, "split.npz"), pairs_i=np.array([p[0] for p in pairs]), pairs_j=np.array([p[1] for p in pairs]),
             pairs_v=np.array([p[2] for p in pairs]), cid=cid, heldout=held, grouped=grouped, random=rand)
    sizes = np.bincount(cid)
    info = {"n": len(seqs), "n_pos": int(y.sum()), "pairs": len(pairs), "clusters": int(cid.max() + 1),
            "largest_cluster": int(sizes.max()), "singletons": int((sizes == 1).sum()),
            "heldout_n": int(held.sum()), "heldout_pos": int(y[held].sum()), "heldout_clusters": int(len(np.unique(cid[held]))),
            "dev_n": int((~held).sum()), "dev_pos": int(y[~held].sum()), "seconds": round(time.time() - t0, 1)}
    json.dump(info, open(os.path.join(a.work, "split.json"), "w"), indent=1)
    print(json.dumps(info), flush=True)


def _load_split(a):
    z = np.load(os.path.join(a.work, "split.npz"))
    pairs = list(zip(z["pairs_i"].tolist(), z["pairs_j"].tolist(), z["pairs_v"].tolist()))
    return pairs, z["cid"], z["heldout"], z["grouped"], z["random"]


def _fit_predict(seqs, y, w, pairs, reference, embed, tr, te):
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    m = train([seqs[i] for i in tr], y[tr], w[tr], reference, embed)
    q = [seqs[i] for i in te]
    s_comp, s_esm = m.raw_scores(q)
    b = blend(s_comp, s_esm, m.grid_comp, m.grid_esm, m.config["w_comp"])
    L = np.array([[len(s)] for s in seqs], float)
    sc = StandardScaler().fit(L[tr])
    lr = LogisticRegression(class_weight="balanced").fit(sc.transform(L[tr]), y[tr], sample_weight=w[tr])
    n = len(seqs)
    pos = np.zeros(n, bool); pos[tr[y[tr] == 1]] = True
    neg = np.zeros(n, bool); neg[tr[y[tr] == 0]] = True
    hit_pos, hit_neg = best_hit(pairs, n, pos), best_hit(pairs, n, neg)
    return {"idx": te, "y": y[te], "comp": s_comp, "esm": s_esm, "blend": b, "length": lr.decision_function(sc.transform(L[te])),
            "hit_pos": hit_pos[te], "hit_neg": hit_neg[te], "ident": np.maximum(hit_pos, hit_neg)[te],
            "flag": b >= m.config["threshold"]}


def _fit_predict_cyto(seqs, y, w, pairs, reference, embed, tr, te):
    from sklearn.linear_model import LogisticRegression
    from sklearn.preprocessing import StandardScaler
    from biotox.heads import LogisticHead
    trs = [seqs[i] for i in tr]
    ref = [s for s in reference if s not in set(trs)]
    head, _ = train_cytotoxicity(trs, y[tr], w[tr], ref, embed)
    q = [seqs[i] for i in te]
    s_esm = head.score(embed(q))
    comp = LogisticHead.fit(comp_feat(trs), y[tr], w[tr])
    L = np.array([[len(s)] for s in seqs], float)
    sc = StandardScaler().fit(L[tr])
    lr = LogisticRegression(class_weight="balanced").fit(sc.transform(L[tr]), y[tr], sample_weight=w[tr])
    n = len(seqs)
    pos = np.zeros(n, bool); pos[tr[y[tr] == 1]] = True
    neg = np.zeros(n, bool); neg[tr[y[tr] == 0]] = True
    hit_pos, hit_neg = best_hit(pairs, n, pos), best_hit(pairs, n, neg)
    return {"idx": te, "y": y[te], "comp": comp.score(comp_feat(q)), "esm": s_esm, "blend": s_esm,
            "length": lr.decision_function(sc.transform(L[te])), "hit_pos": hit_pos[te], "hit_neg": hit_neg[te],
            "ident": np.maximum(hit_pos, hit_neg)[te], "flag": np.zeros(len(te), bool)}


def _task_reference(a, seqs):
    """Hemolysis: the reference file. Cytotoxicity: every DBAASP sequence that is not a cytotoxicity training row."""
    reference = read_reference(a.reference)
    if a.task == "cytotoxicity":
        hemo = [ln.split("\t")[0] for ln in open(a.hemolysis_train).read().splitlines()[1:]]
        reference = sorted((set(reference) | set(hemo)) - set(seqs))
    return reference


def stage_predict(a):
    seqs, y, w = read_training(a.train)
    reference = _task_reference(a, seqs)
    fit_predict = _fit_predict_cyto if a.task == "cytotoxicity" else _fit_predict
    embed = lookup_embedder(load_embeddings(a.emb))
    pairs, cid, held, grouped, rand = _load_split(a)
    dev = np.where(~held)[0]
    for scheme, folds in (("grouped", grouped), ("random", rand)):
        parts = []
        for f in range(K):
            t0 = time.time()
            te = np.where(folds == f)[0]
            tr = np.setdiff1d(dev, te)
            parts.append(fit_predict(seqs, y, w, pairs, reference, embed, tr, te))
            parts[-1]["fold"] = np.full(len(te), f)
            print(f"{scheme} fold {f}: train {len(tr)} test {len(te)}  {time.time() - t0:.0f}s", flush=True)
        np.savez(os.path.join(a.work, f"pred_{scheme}.npz"), **{k: np.concatenate([p[k] for p in parts]) for k in parts[0]})
    t0 = time.time()
    te = np.where(held)[0]
    p = fit_predict(seqs, y, w, pairs, reference, embed, dev, te)
    p["fold"] = np.zeros(len(te), int)
    np.savez(os.path.join(a.work, "pred_heldout.npz"), **p)
    print(f"held-out: train {len(dev)} test {len(te)}  {time.time() - t0:.0f}s", flush=True)


def _band(ident):
    return np.array([int(sum(v >= e for e in EDGES)) for v in ident])


def _stat_pair(kind):
    def f(yy, ss):
        if len(set(yy.tolist())) < 2:
            return float("nan")
        return auroc(yy, ss) if kind == "auroc" else average_precision(yy, ss)
    return f


def _metrics(y, arms, cid, mask, n_boot):
    out = {"n": int(mask.sum()), "n_pos": int(y[mask].sum()), "base_rate": float(y[mask].mean()) if mask.any() else None}
    if mask.sum() < 20 or len(set(y[mask].tolist())) < 2:
        out["note"] = "too few rows or one class"
        return out
    for name, s in arms.items():
        row = {}
        for kind in ("auroc", "ap"):
            p, lo, hi, _ = cluster_bootstrap(_stat_pair(kind), (y[mask], s[mask]), cid[mask], n_boot, SEED)
            row[kind] = [round(p, 4), round(lo, 4), round(hi, 4)]
        out[name] = row
    return out


def stage_report(a):
    seqs, y, w = read_training(a.train)
    pairs, cid, held, grouped, rand = _load_split(a)
    rep = {}
    for scheme in ("grouped", "random", "heldout"):
        z = dict(np.load(os.path.join(a.work, f"pred_{scheme}.npz")))
        idx = z["idx"]
        main_arm = {"blend": z["blend"], "esm_forest": z["esm"]} if a.task == "hemolysis" else {"esm_logistic": z["esm"]}
        arms = {**main_arm, "composition": z["comp"], "length_only": z["length"],
                "besthit_to_positives": z["hit_pos"], "nearest_neighbour_label": z["hit_pos"] - z["hit_neg"]}
        yy, cc, band = z["y"], cid[idx], _band(z["ident"])
        sec = {"all": _metrics(yy, arms, cc, np.ones(len(idx), bool), a.boot)}
        for b, nm in enumerate(BAND_NAMES):
            sec[nm] = _metrics(yy, arms, cc, band == b, a.boot)
        if scheme != "heldout":
            f = z["fold"]
            sec["per_fold_blend_auroc"] = [round(auroc(yy[f == k], z["blend"][f == k]), 4) for k in range(K)]
        sec["flag_rate"] = float(z["flag"].mean())
        sec["flag_precision"] = float(yy[z["flag"]].mean()) if z["flag"].any() else None
        sec["flag_recall"] = float(z["flag"][yy == 1].mean())
        sec["max_identity_to_train"] = round(float(z["ident"].max()), 3)
        sec["rows_at_or_above_0.60"] = int((z["ident"] >= 0.60).sum())
        rep[scheme] = sec
    json.dump(rep, open(os.path.join(a.work, "report.json"), "w"), indent=1)
    for scheme, sec in rep.items():
        print(f"\n== {scheme}")
        for band, d in sec.items():
            if not isinstance(d, dict) or "n" not in d:
                print(f"  {band}: {d}")
                continue
            print(f"  {band:22s} n={d['n']:5d} pos={d['n_pos']:4d}")
            for arm in ("blend", "esm_forest", "esm_logistic", "composition", "length_only", "besthit_to_positives", "nearest_neighbour_label"):
                if arm in d:
                    print(f"      {arm:24s} AUROC {d[arm]['auroc'][0]:.3f} [{d[arm]['auroc'][1]:.3f}, {d[arm]['auroc'][2]:.3f}]   "
                          f"AP {d[arm]['ap'][0]:.3f} [{d[arm]['ap'][1]:.3f}, {d[arm]['ap'][2]:.3f}]")


def stage_final_cyto(a):
    seqs, y, w = read_training(a.train)
    reference = _task_reference(a, seqs)
    embed = lookup_embedder(load_embeddings(a.emb))
    pairs, cid, held, grouped, rand = _load_split(a)
    head, grid = train_cytotoxicity(seqs, y, w, reference, embed)
    m = BioToxModel.load(a.release)
    m.cyto, m.grid_cyto = head, grid
    m.config["cytotoxicity"] = {
        "head": "standardised ESM-2 vectors -> logistic regression, C=0.1, class-balanced; rank score in 0..1 through grid_cyto; no flag",
        "training_data": "DBAASP human nucleated cells, 50% effect rows only (IC50, CC50, LC50, 50% cell death/cytotoxicity/killing), median <= 100 uM, weight min(n,4)",
        "n_train": len(seqs), "n_positive": int(y.sum()), "n_clusters_060": int(cid.max() + 1), "n_reference": len(reference)}
    m.save(a.release)
    print(f"added cytotoxicity head to {a.release}: {len(seqs)} rows, {int(y.sum())} positive", flush=True)


def stage_final(a):
    if a.task == "cytotoxicity":
        return stage_final_cyto(a)
    seqs, y, w = read_training(a.train)
    reference = read_reference(a.reference)
    embed = lookup_embedder(load_embeddings(a.emb))
    pairs, cid, held, grouped, rand = _load_split(a)
    lens = np.array([len(s) for s in seqs])
    extra = {"name": "biotox-dbaasp-v1", "n_positive": int(y.sum()), "n_clusters_060": int(cid.max() + 1),
             "training_length_median": float(np.median(lens)), "training_length_max": int(lens.max()),
             "training_data": "DBAASP human-erythrocyte hemolysis, 50% lysis rows only, median HC50 <= 100 uM, weight min(n,4); see DATA_PROVENANCE.md",
             "reference_population": "DBAASP sequences that are not training rows (label-free)",
             "seeds": list(SEEDS)}
    m = train(seqs, y, w, reference, embed, a.release, extra_config=extra)
    print(f"wrote {a.release}: {m.config['n_train']} rows, {m.config['trees']} trees, threshold {m.config['threshold']:.4f}", flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=["split", "predict", "report", "final"])
    ap.add_argument("--train", required=True)
    ap.add_argument("--reference", required=True)
    ap.add_argument("--emb", required=True)
    ap.add_argument("--work", required=True)
    ap.add_argument("--release", default=None)
    ap.add_argument("--boot", type=int, default=2000)
    ap.add_argument("--task", choices=["hemolysis", "cytotoxicity"], default="hemolysis")
    ap.add_argument("--hemolysis-train", default=None, help="with --task cytotoxicity: the hemolysis training table (its rows join the reference)")
    a = ap.parse_args()
    os.makedirs(a.work, exist_ok=True)
    {"split": stage_split, "predict": stage_predict, "report": stage_report, "final": stage_final}[a.stage](a)


if __name__ == "__main__":
    main()
