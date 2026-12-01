"""Validation, selection and the single final test of the protocol in docs/TOXIN_PREREGISTRATION.md.

    python -m biotox.toxin.experiment validate --data DATA --work WORK     fit all arms on `train`, score `val`, apply the selection rule -> selected.json
    python -m biotox.toxin.experiment final    --data DATA --work WORK     test the frozen rule ONCE (time test + cluster test) -> final_results.json

`validate` never reads a test row's label; `final` refuses to run without `selected.json` and refuses to run a second time (--allow-rerun is logged).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import pickle
import time

import numpy as np

from . import arms as A
from . import evaluate as E
from . import homology as H
from .pipeline import load_tables, unique_rows
from . import splits as S

SIMPLICITY = ("H", "LR", "RF", "B_H_LR", "B_H_RF")
TOL = 0.005
FLAG_Q, UNSURE_Q, OOD_Q = 0.99, 0.95, 0.995


def load_state(data_dir, work):
    matched, natural, background = load_tables(data_dir)
    split = {}
    with open(os.path.join(work, "split.tsv")) as f:
        next(f)
        for ln in f:
            a, c, fo = ln.rstrip("\n").split("\t")
            split[a] = (c, fo)
    for t in (matched, natural, background):
        for r in t:
            r["cluster"], r["fold"] = split[r["accession"]]
    sets = S.protocol_sets(matched, natural, background)
    accs = open(os.path.join(work, "embedded_accessions.txt")).read().split("\n")
    emb_index = {a: i for i, a in enumerate(accs)}
    E_ = np.load(os.path.join(work, "embeddings.npy"))
    best = json.load(open(os.path.join(work, "best_hits_train.json")))
    return sets, emb_index, E_, best, (matched, natural, background)


def tables(sets, emb_index, E_, best):
    return {k: A.Table(v, emb_index, E_, best if k != "train" else None) for k, v in sets.items()}


def criterion(y, score, ident):
    b = E.band_of_ident(ident)
    v = [E.auroc(y[b == k], np.asarray(score)[b == k]) for k in (0, 1)]
    return float(np.mean(v)) if all(x == x for x in v) else float("nan")


def band_auroc(y, score, ident):
    b = E.band_of_ident(ident)
    return {H.BAND_NAMES[k]: (E.auroc(y[b == k], np.asarray(score)[b == k]), int((b == k).sum()), int(y[b == k].sum())) for k in range(4)}


def blend_scores(h, l, g_h, g_l, w):
    return w * g_h(h) + (1.0 - w) * g_l(l)


def raw_rule_scores(rule, tab, learned, models_pack):
    """Raw score of the selected rule on a Table, from fitted models and the stored grids."""
    fam, p = rule["family"], rule["params"]
    h = tab.h_score()
    sc = A.score_learned(models_pack["learned"], tab)
    if fam == "H":
        return h
    if fam == "LR":
        return sc[f"lr_{p['C']}"]
    if fam == "RF":
        return sc["rf"]
    g_h, g_l = models_pack["g_h"], models_pack["g_l"][fam][str(p.get("C", "rf"))]
    l = sc[f"lr_{p['C']}"] if fam == "B_H_LR" else sc["rf"]
    return blend_scores(h, l, g_h, g_l, p["w"])


def cmd_validate(a):
    sets, emb_index, E_, best, _ = load_state(a.data, a.work)
    T = tables(sets, emb_index, E_, best)
    tr, va = T["train"], T["val"]
    log = lambda *x: print(time.strftime("%H:%M:%S"), *x, flush=True)
    pack_path = os.path.join(a.work, "protocol_models.pkl")
    if os.path.exists(pack_path):
        pack = pickle.load(open(pack_path, "rb"))
    else:
        pack = {"learned": A.fit_learned(tr, log), "baselines": A.fit_baselines(tr, log)}
        mu, P = A.mahalanobis_fit(tr.X)
        pack["mahalanobis"] = (mu, P)
        pickle.dump(pack, open(pack_path, "wb"))
    y, ident = va.y, va.ident()
    neg = y == 0
    h = va.h_score()
    sc = A.score_learned(pack["learned"], va)
    g_h = E.ecdf_map(h[neg])
    cand, detail = {}, {}
    # families, with their grids of hyper-parameters
    cand["H"] = [({}, criterion(y, h, ident), h)]
    cand["LR"] = [({"C": C}, criterion(y, sc[f"lr_{C}"], ident), sc[f"lr_{C}"]) for C in A.LR_GRID]
    cand["RF"] = [({}, criterion(y, sc["rf"], ident), sc["rf"])]
    g_l_store = {"B_H_LR": {}, "B_H_RF": {}}
    cand["B_H_LR"], cand["B_H_RF"] = [], []
    for C in A.LR_GRID:
        g_l = E.ecdf_map(sc[f"lr_{C}"][neg]); g_l_store["B_H_LR"][str(C)] = g_l
        for w in A.W_GRID:
            s = blend_scores(h, sc[f"lr_{C}"], g_h, g_l, w)
            cand["B_H_LR"].append(({"C": C, "w": w}, criterion(y, s, ident), s))
    g_l = E.ecdf_map(sc["rf"][neg]); g_l_store["B_H_RF"]["rf"] = g_l
    for w in A.W_GRID:
        s = blend_scores(h, sc["rf"], g_h, g_l, w)
        cand["B_H_RF"].append(({"w": w}, criterion(y, s, ident), s))
    best_of = {}
    for fam, lst in cand.items():
        p, c, s = max(lst, key=lambda t: (t[1] if t[1] == t[1] else -1))
        best_of[fam] = {"params": p, "criterion": c, "band_auroc": band_auroc(y, s, ident)}
        detail[fam] = [{"params": q, "criterion": cc} for q, cc, _ in lst]
    top = max(v["criterion"] for v in best_of.values())
    chosen = next(f for f in SIMPLICITY if best_of[f]["criterion"] >= top - TOL)
    rule = {"family": chosen, "params": best_of[chosen]["params"], "criterion": best_of[chosen]["criterion"]}
    # grids and thresholds, from validation negatives only
    pack["g_h"] = g_h
    pack["g_l"] = g_l_store
    raw_val = raw_rule_scores(rule, va, None, pack)
    mu, P = pack["mahalanobis"]
    d_val = A.mahalanobis(va.X, mu, P)
    thr = {"flag_raw": float(np.quantile(raw_val[neg], FLAG_Q)), "unsure_raw": float(np.quantile(raw_val[neg], UNSURE_Q)),
           "ood_distance": float(np.quantile(d_val, OOD_Q))}
    # thresholds at FPR 1% / 5% for every arm (used by the final report)
    base = A.score_baselines(pack["baselines"], va)
    arm_scores = {"H": h, "NN": va.nn_score(), **{k: v for k, v in sc.items()}, **base}
    pack["thresholds"] = {k: {"fpr1": E.threshold_at_fpr(v[neg], 0.01), "fpr5": E.threshold_at_fpr(v[neg], 0.05)} for k, v in arm_scores.items()}
    pickle.dump(pack, open(pack_path, "wb"))
    sel = {"rule": rule, "thresholds": thr, "candidates": best_of, "grids_tried": detail, "tolerance": TOL, "criterion": "mean validation AUROC, bands <0.30 and 0.30-0.60",
           "validation": {"n": len(y), "positives": int(y.sum()), "bands": {H.BAND_NAMES[k]: int((E.band_of_ident(ident) == k).sum()) for k in range(4)}},
           "baseline_validation_auroc_by_band": {k: band_auroc(y, v, ident) for k, v in {**{kk: vv for kk, vv in base.items()}, "NN": va.nn_score()}.items()},
           "created_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())}
    json.dump(sel, open(os.path.join(a.work, "selected.json"), "w"), indent=1, default=float)
    print(json.dumps({k: sel[k] for k in ("rule", "thresholds", "validation")}, indent=1, default=float))
    for fam, v in best_of.items():
        print(fam, v["params"], round(v["criterion"], 4), {k: round(x[0], 3) for k, x in v["band_auroc"].items()})
    for k, v in sel["baseline_validation_auroc_by_band"].items():
        print("baseline", k, {b: round(x[0], 3) for b, x in v.items()})


def cmd_final(a):
    sel_path = os.path.join(a.work, "selected.json")
    log_path = os.path.join(a.work, "final_run.json")
    if not os.path.exists(sel_path):
        raise SystemExit("selected.json is missing: run `validate` first")
    if not a.dry_run:
        if os.path.exists(log_path) and not a.allow_rerun:
            raise SystemExit("the final test was already run (final_run.json): this is a once-only test; --allow-rerun is logged")
        with open(log_path, "w") as f:
            json.dump({"started_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "selected_sha256": hashlib.sha256(open(sel_path, "rb").read()).hexdigest(),
                       "rerun": bool(a.allow_rerun)}, f)
    sel = json.load(open(sel_path))
    sets, emb_index, E_, best, _ = load_state(a.data, a.work)
    T = tables(sets, emb_index, E_, best)
    if a.dry_run:                       # debugging of the report code on VALIDATION rows: never writes the final files
        for k in ("test_time", "test_cluster"):
            T[k] = T["val"]
            for r in T[k].rows:
                r["matched"] = 1
    pack = pickle.load(open(os.path.join(a.work, "protocol_models.pkl"), "rb"))
    rule, thr = sel["rule"], sel["thresholds"]
    mu, P = pack["mahalanobis"]
    results = {"rule": rule, "dry_run": bool(a.dry_run)}
    rng = np.random.default_rng(7)
    cLR = sel["candidates"]["LR"]["params"]["C"]
    cL, wL = sel["candidates"]["B_H_LR"]["params"]["C"], sel["candidates"]["B_H_LR"]["params"]["w"]
    wR = sel["candidates"]["B_H_RF"]["params"]["w"]
    # post-hoc arm: logistic regression with group-balanced sample weights (training set only, same C as the selected rule)
    tr = T["train"]
    lr_gb = A.LogisticHead.fit(tr.X, tr.y, sample_weight=A.group_balanced_weights(tr), C=cLR)

    def arms_for(tab):
        learned = A.score_learned(pack["learned"], tab)
        out = {"H": tab.h_score(), "NN": tab.nn_score(), "LR": learned[f"lr_{cLR}"], "RF": learned["rf"]}
        out["B_H_LR"] = blend_scores(out["H"], learned[f"lr_{cL}"], pack["g_h"], pack["g_l"]["B_H_LR"][str(cL)], wL)
        out["B_H_RF"] = blend_scores(out["H"], learned["rf"], pack["g_h"], pack["g_l"]["B_H_RF"]["rf"], wR)
        out.update(A.score_baselines(pack["baselines"], tab))
        out["LR_group_balanced_posthoc"] = lr_gb.score(tab.X)
        out["random"] = rng.uniform(size=len(tab.y))
        out["SELECTED"] = out["LR"] if rule["family"] == "LR" else raw_rule_scores(rule, tab, None, pack)
        return out

    va = T["val"]; vneg = va.y == 0
    vs = arms_for(va)
    thresholds = {k: dict(v) for k, v in pack["thresholds"].items()}
    thresholds["LR"] = thresholds[f"lr_{cLR}"]; thresholds["RF"] = thresholds["rf"]
    thresholds["SELECTED"] = {"fpr1": thr["flag_raw"], "fpr5": thr["unsure_raw"]}
    for k in ("B_H_LR", "B_H_RF", "LR_group_balanced_posthoc"):
        thresholds[k] = {"fpr1": E.threshold_at_fpr(vs[k][vneg], 0.01), "fpr5": E.threshold_at_fpr(vs[k][vneg], 0.05)}
    results["thresholds_from_validation_negatives"] = thresholds
    for name in ("test_time", "test_cluster"):
        tab = T[name]
        scores = arms_for(tab)
        res = {"all_rows": E.band_table(tab.y, scores, tab.ident(), tab.cluster, thresholds, B=a.boot, reference="H")}
        res["within_group"] = E.within_group_macro(tab.y, {k: v for k, v in scores.items() if k != "random"}, [r["group"] for r in tab.rows])
        if name == "test_time":
            m = np.array([int(r["matched"]) for r in tab.rows], bool)
            res["matched_subset"] = E.band_table(tab.y[m], {k: v[m] for k, v in scores.items()}, tab.ident()[m], tab.cluster[m], thresholds, B=a.boot, reference="H")
            res["natural_prevalence"] = float(tab.y.mean())
        else:
            m = np.ones(len(tab.y), bool)
        tiers = np.array([str(r.get("tier", "")) for r in tab.rows])
        keep = m & ((tab.y == 1) | (tiers == "1"))
        if keep.sum():
            res["tier1_negatives_only"] = E.band_table(tab.y[keep], {k: v[keep] for k, v in scores.items() if k in ("H", "NN", "SELECTED", "taxonomy", "length", "composition_forest")},
                                                       tab.ident()[keep], tab.cluster[keep], thresholds, B=max(a.boot // 2, 200), reference="H")["all"]
        lb = {}
        for lo, hi in ((36, 50), (51, 100), (101, 200), (201, 400), (401, 1000)):
            mm = (tab.length >= lo) & (tab.length <= hi)
            ys = tab.y[mm]
            if ys.sum() >= 5 and (1 - ys).sum() >= 5:
                lb[f"{lo}-{hi}"] = {"n": int(mm.sum()), "positives": int(ys.sum()), **{f"auroc_{k}": E.auroc(ys, scores[k][mm]) for k in ("SELECTED", "H", "length", "taxonomy", "composition_forest")}}
        res["by_length"] = lb
        d = A.mahalanobis(tab.X, mu, P)
        sraw = scores["SELECTED"]
        call = np.where(d > thr["ood_distance"], "out_of_domain", np.where(sraw >= thr["flag_raw"], "flag", np.where(sraw >= thr["unsure_raw"], "unsure", "clear")))
        bands = E.band_of_ident(tab.ident())
        cc = {}
        for nm, sel_m in [("all", np.ones(len(tab.y), bool))] + [(H.BAND_NAMES[k], bands == k) for k in range(4)]:
            pos, neg_ = sel_m & (tab.y == 1), sel_m & (tab.y == 0)
            cc[nm] = {"positives": int(pos.sum()), "negatives": int(neg_.sum()),
                      **{f"toxin_called_{c}": int((call[pos] == c).sum()) for c in ("flag", "unsure", "clear", "out_of_domain")},
                      **{f"nontoxin_called_{c}": int((call[neg_] == c).sum()) for c in ("flag", "unsure", "clear", "out_of_domain")}}
        res["calls_selected"] = cc
        results[name] = res
    bg = T["background"]
    bsc = arms_for(bg)["SELECTED"]
    dbg = A.mahalanobis(bg.X, mu, P)
    results["background"] = {"n": len(bsc), "flag_rate": float((bsc >= thr["flag_raw"]).mean()), "flag_or_unsure_rate": float((bsc >= thr["unsure_raw"]).mean()),
                             "ood_rate": float((dbg > thr["ood_distance"]).mean())}
    ppath = os.path.join(a.work, "probes.tsv")
    if os.path.exists(ppath):
        kinds = [ln.split("\t")[1] for ln in open(ppath).read().split("\n")[1:] if ln]
        PE = np.load(os.path.join(a.work, "probes_embeddings.npy"))
        lrm = pack["learned"][f"lr_{cLR}"]
        ps = lrm.score(PE); pd_ = A.mahalanobis(PE, mu, P)
        results["probes"] = {k: {"n": int(sum(x == k for x in kinds)),
                                 "flag_rate": float((ps[np.array(kinds) == k] >= thr["flag_raw"]).mean()),
                                 "flag_or_unsure_rate": float((ps[np.array(kinds) == k] >= thr["unsure_raw"]).mean()),
                                 "out_of_domain_rate": float((pd_[np.array(kinds) == k] > thr["ood_distance"]).mean())} for k in sorted(set(kinds))}
    out = os.path.join(a.work, "final_results_dryrun.json" if a.dry_run else "final_results.json")
    json.dump(results, open(out, "w"), indent=1, default=float)
    print("done ->", out)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="biotox.toxin.experiment")
    sub = ap.add_subparsers(dest="cmd", required=True)
    for n in ("validate", "final"):
        p = sub.add_parser(n); p.add_argument("--data", required=True); p.add_argument("--work", required=True)
        if n == "final":
            p.add_argument("--boot", type=int, default=2000); p.add_argument("--allow-rerun", action="store_true"); p.add_argument("--dry-run", action="store_true")
    a = ap.parse_args(argv)
    {"validate": cmd_validate, "final": cmd_final}[a.cmd](a)


if __name__ == "__main__":
    main()
