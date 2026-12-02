#!/usr/bin/env python3
"""Evaluate one endpoint by novelty (protocol: docs/g2_protocol.md), apply the decision rule, and (if served) fit and export the weights.

  python scripts/run_endpoint.py --table tables/skin_sens.tsv --endpoint skin_sens --out results --weights weights --alerts skin_sensitisation --repeats 3 --jobs 8
Table columns: id, smiles, label (0/1)  [+ any extra columns, ignored]."""
from __future__ import annotations

import argparse, csv, hashlib, json, os, sys, time, platform
from collections import Counter

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from joblib import Parallel, delayed
from stox_own import chem, evalkit as E, alerts as A, predict as P


def load_table(path, endpoint):
    rows = list(csv.DictReader(open(path), delimiter="\t"))
    drop = Counter()
    by_ik = {}
    for r in rows:
        mol, smi, ik = chem.standardise(r["smiles"])
        if mol is None:
            drop[smi] += 1
            continue
        by_ik.setdefault(ik, {"smiles": smi, "labels": [], "ids": []})
        by_ik[ik]["labels"].append(int(r["label"]))
        by_ik[ik]["ids"].append(r["id"])
    keep, ties, conflicts = [], 0, 0
    for ik, v in by_ik.items():
        n1, n = sum(v["labels"]), len(v["labels"])
        if n1 * 2 == n and n > 1:
            ties += 1
            continue
        if 0 < n1 < n:
            conflicts += 1
        keep.append((ik, v["smiles"], int(n1 * 2 > n), ";".join(v["ids"][:3])))
    info = {"rows_in": len(rows), "dropped_standardisation": dict(drop), "unique_compounds": len(by_ik), "label_ties_dropped": ties,
            "label_conflicts_resolved_by_majority": conflicts, "n": len(keep), "positives": int(sum(k[2] for k in keep))}
    info["minority_fraction"] = min(info["positives"], info["n"] - info["positives"]) / max(1, info["n"])
    return keep, info


def one_fold(task, C, B, D, y, groups, names, alert_counts, kind_seed):
    seed, fi, tr, te = task
    best, inner = E.select_family(C[tr], D[tr], y[tr], groups[tr], seed)
    f = E.fit_family(best, C[tr], D[tr], y[tr], seed)
    raw = E.predict_family(f, C[te], D[te])
    S = chem.tanimoto_matrix(B[te], B[tr])
    base = E.baseline_scores(tr, te, y, B, D, names, alert_counts, S)
    return {"seed": seed, "fold": fi, "te": te, "raw": raw, "base": base, "maxsim": S.max(axis=1), "family": best, "inner": inner}


def fmt(x):
    return None if x is None or (isinstance(x, float) and np.isnan(x)) else round(float(x), 4)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--table", required=True); ap.add_argument("--endpoint", required=True)
    ap.add_argument("--out", default="results"); ap.add_argument("--weights", default="weights")
    ap.add_argument("--alerts", default="none", choices=["none", "carcinogenicity", "skin_sensitisation"])
    ap.add_argument("--repeats", type=int, default=3); ap.add_argument("--jobs", type=int, default=8)
    ap.add_argument("--external", default=None, help="second-source table for a source split (train on the main table, test on the external one)")
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--export-anyway", action="store_true", help="TEST ONLY: export weights even if the decision rule says not to serve (never used for released weights)")
    a = ap.parse_args()
    t0 = time.time()
    os.makedirs(a.out, exist_ok=True)
    rec, info = load_table(a.table, a.endpoint)
    res = {"endpoint": a.endpoint, "table": os.path.basename(a.table), "data": info}
    eligible = info["n"] >= 300 and info["minority_fraction"] >= 0.10
    res["eligible"] = bool(eligible)
    print(a.endpoint, info, "eligible" if eligible else "NOT ELIGIBLE", flush=True)
    if not eligible:
        res["decision"] = {"status": "not_built", "why": "needs at least 300 compounds and a minority class of at least 10%"}
        json.dump(res, open(os.path.join(a.out, a.endpoint + ".json"), "w"), indent=1)
        return
    iks = [r[0] for r in rec]; smiles = [r[1] for r in rec]; y = np.array([r[2] for r in rec], dtype=int)
    mols = [chem.standardise(s)[0] for s in smiles]
    C, B, D = chem.featurise(mols)
    names = chem.DESCRIPTOR_NAMES
    alert_counts = {"alerts_generic": np.array([A.generic_alert_count(m) for m in mols])}
    if a.alerts != "none":
        alert_counts["alerts_own"] = np.array([A.own_alert_count(m, a.alerts) for m in mols])
    groups = E.butina(B, 0.6)
    res["clusters"] = {"n_clusters": int(groups.max() + 1), "singletons": int((np.bincount(groups) == 1).sum())}
    print("featurised", C.shape, D.shape, "clusters", res["clusters"], round(time.time() - t0), "s", flush=True)

    # ---- repeated grouped folds -------------------------------------------------------------------------------
    tasks, fold_lists = [], {}
    for seed in range(a.repeats):
        fl = E.folds(y, groups, seed)
        fold_lists[seed] = fl
        for fi, (tr, te) in enumerate(fl):
            tasks.append((seed, fi, tr, te))
    outs = Parallel(n_jobs=a.jobs, verbose=0)(delayed(one_fold)(t, C, B, D, y, groups, names, alert_counts, 0) for t in tasks)
    print("folds done", round(time.time() - t0), "s", flush=True)
    base_names = list(outs[0]["base"].keys())
    allnames = ["model"] + base_names
    oof, maxsim, bandidx, fam_count = {}, {}, {}, Counter()
    inner_scores = {}
    for seed in range(a.repeats):
        oof[seed] = {k: np.full(len(y), np.nan) for k in allnames}
        maxsim[seed] = np.full(len(y), np.nan)
    for o in outs:
        s = o["seed"]
        oof[s]["model"][o["te"]] = o["raw"]
        for k, v in o["base"].items():
            oof[s][k][o["te"]] = v
        maxsim[s][o["te"]] = o["maxsim"]
        fam_count[o["family"]] += 1
        inner_scores[f"{s}.{o['fold']}"] = {k: fmt(v) for k, v in o["inner"].items()}
    for s in oof:
        assert not any(np.isnan(oof[s][k]).any() for k in allnames)
        bandidx[s] = E.band_index(maxsim[s])
    prev_all = float(y.mean())
    res["families_chosen"] = dict(fam_count)

    # ---- metrics: overall and per band, model and baselines ---------------------------------------------------
    def per_scope(name):
        out = {}
        for scope in ["all"] + list(E.BAND_NAMES):
            vals = []
            for s in oof:
                m = np.ones(len(y), bool) if scope == "all" else bandidx[s] == E.BAND_NAMES.index(scope)
                sc = oof[s][name]
                vals.append(E.metrics(y[m], sc[m], prev_all))
            keys = ["auroc", "auprc", "mcc", "bacc"]
            agg = {k: fmt(np.nanmean([v[k] for v in vals])) if not all(np.isnan(v[k]) for v in vals) else None for k in keys}
            agg["n_mean"] = fmt(np.mean([v["n"] for v in vals])); agg["pos_mean"] = fmt(np.mean([v["pos"] for v in vals]))
            out[scope] = agg
        return out
    res["scores"] = {nm: per_scope(nm) for nm in allnames}
    res["scores"]["majority"] = {"all": {"auroc": 0.5, "auprc": fmt(prev_all), "mcc": 0.0, "bacc": 0.5}}
    best_bl = max(base_names, key=lambda k: res["scores"][k]["all"]["auroc"] or 0)
    res["best_trivial_baseline"] = best_bl
    res["band_counts"] = {sc: {"n_mean": res["scores"]["model"][sc]["n_mean"], "pos_mean": res["scores"]["model"][sc]["pos_mean"]} for sc in E.BAND_NAMES}

    # ---- bootstrap ----------------------------------------------------------------------------------------------
    boot = E.cluster_bootstrap(oof, y, groups, bandidx, allnames, best_bl, B=a.boot)
    res["bootstrap"] = boot

    # ---- calibration (cross-fitted) and call thresholds ---------------------------------------------------------
    cal, cal_all_p, cal_all_y, cal_band = [], [], [], []
    for s in oof:
        p = E.crossfit_platt(oof[s]["model"], y, fold_lists[s])
        cal.append({"brier": E.brier(p, y)})
        cal_all_p.append(p); cal_all_y.append(y); cal_band.append(bandidx[s])
    pp, yy, bb = np.concatenate(cal_all_p), np.concatenate(cal_all_y), np.concatenate(cal_band)
    t_clear, t_flag = E.call_thresholds(pp, yy)
    flag = pp >= t_flag
    clear = (pp <= t_clear) if t_clear is not None else np.zeros(len(pp), bool)
    res["calibration"] = {"brier_model": fmt(np.mean([c["brier"] for c in cal])), "brier_prevalence": fmt(prev_all * (1 - prev_all)),
                          "reliability": [{k: fmt(v) if k != "n" else v for k, v in r.items()} for r in E.reliability(pp, yy)]}
    res["calls"] = {"t_clear": fmt(t_clear), "t_flag": fmt(t_flag), "share_flag": fmt(flag.mean()), "share_clear": fmt(clear.mean()),
                    "flag_precision": fmt(yy[flag].mean()) if flag.any() else None, "clear_npv": fmt(1 - yy[clear].mean()) if clear.any() else None,
                    "base_rate": fmt(prev_all),
                    "by_band": {E.BAND_NAMES[b]: {"share_flag": fmt(flag[bb == b].mean()) if (bb == b).any() else None,
                                                  "flag_precision": fmt(yy[(bb == b) & flag].mean()) if ((bb == b) & flag).any() else None,
                                                  "share_clear": fmt(clear[bb == b].mean()) if (bb == b).any() else None,
                                                  "clear_npv": fmt(1 - yy[(bb == b) & clear].mean()) if ((bb == b) & clear).any() else None} for b in range(4)}}

    # ---- random-split reference (optimism), one repeat -----------------------------------------------------------
    from sklearn.model_selection import StratifiedKFold
    fam_ref = fam_count.most_common(1)[0][0]
    rnd = np.full(len(y), np.nan)
    for tr, te in StratifiedKFold(5, shuffle=True, random_state=0).split(np.zeros(len(y)), y):
        f = E.fit_family(fam_ref, C[tr], D[tr], y[tr], 0)
        rnd[te] = E.predict_family(f, C[te], D[te])
    res["random_split_reference"] = {"family": fam_ref, "auroc": round(float(E.auroc(y, rnd)), 6), "note": "same family as most often chosen, random compounds held out; shown only to size the optimism of a pooled random split"}

    # ---- decision (protocol section 5) ------------------------------------------------------------------------
    sc = res["scores"]
    r1_diff = sc["model"]["all"]["auroc"] - sc[best_bl]["all"]["auroc"]
    r1 = bool(r1_diff >= 0.05 and boot["diff_vs_best_baseline"]["ci"][0] > 0)
    lo = sc["model"]["<0.4"]
    lo_ok_n = (lo["pos_mean"] or 0) >= 20 and ((lo["n_mean"] or 0) - (lo["pos_mean"] or 0)) >= 20
    r2 = bool(lo_ok_n and lo["auroc"] is not None and lo["auroc"] >= 0.60)
    # inside the gate: bands >= 0.4 together
    gate_aurocs = {}
    for name in allnames:
        v = []
        for s in oof:
            m = bandidx[s] >= 1
            v.append(E.auroc(y[m], oof[s][name][m]))
        gate_aurocs[name] = fmt(np.nanmean(v))
    best_bl_gate = max(base_names, key=lambda k: gate_aurocs[k] or 0)
    r3 = bool(gate_aurocs["model"] is not None and gate_aurocs["model"] >= 0.65 and gate_aurocs["model"] >= (gate_aurocs[best_bl_gate] or 0))
    if not r1:
        status = "not_served"
    elif r2:
        status = "served"
    elif r3:
        status = "served_gated"
    else:
        status = "not_served"
    res["decision"] = {"R1_beats_best_baseline_by_0.05_ci_excludes_0": r1, "R1_difference": fmt(r1_diff), "R1_ci": [fmt(v) for v in boot["diff_vs_best_baseline"]["ci"]], "best_baseline": best_bl,
                       "R2_band_lt_0.4_auroc_at_least_0.60": r2, "R2_band_lt_0.4_auroc": lo["auroc"], "R2_band_evaluable": bool(lo_ok_n),
                       "R3_in_gate_auroc_ge_0.65_and_ge_best_baseline": r3, "gate_aurocs": gate_aurocs, "best_baseline_in_gate": best_bl_gate, "status": status}
    lit = [k for k in base_names if k != "physchem12"]            # the baselines named in the task brief (nearest neighbour, alerts, MW/logP); physchem12 is the extra, stricter one of the protocol
    lit_best = max(lit, key=lambda k: sc[k]["all"]["auroc"] or 0)
    lit_ci = boot["diff_vs_each_baseline"][lit_best]["ci"]
    lit_diff = sc["model"]["all"]["auroc"] - sc[lit_best]["all"]["auroc"]
    lit_r1 = bool(lit_diff >= 0.05 and lit_ci[0] > 0)
    res["sensitivity_brief_literal_baselines"] = {"note": "NOT the decision: R1 recomputed against the baselines named in the brief only (no physchem12). The protocol decision above is the binding one.", "best_baseline": lit_best,
                                                  "diff": fmt(lit_diff), "ci": [fmt(v) for v in lit_ci], "R1": lit_r1,
                                                  "would_be_status": ("not_served" if not lit_r1 else "served" if r2 else "served_gated" if r3 else "not_served")}
    np.savez_compressed(os.path.join(a.out, a.endpoint + "_oof.npz"), y=y, groups=groups, ids=np.array(iks), **{f"r{s}_{k}": oof[s][k] for s in oof for k in allnames}, **{f"r{s}_maxsim": maxsim[s] for s in oof})
    print(a.endpoint, "DECISION", status, res["decision"], flush=True)

    # ---- source split ---------------------------------------------------------------------------------------------
    if a.external:
        erec, einfo = load_table(a.external, a.endpoint + "_external")
        have = set(iks)
        erec = [r for r in erec if r[0] not in have]
        em = [chem.standardise(r[1])[0] for r in erec]
        Ce, Be, De = chem.featurise(em)
        ye = np.array([r[2] for r in erec])
        best, inner = E.select_family(C, D, y, groups, 0)
        f = E.fit_family(best, C, D, y, 0)
        rawe = E.predict_family(f, Ce, De)
        S = chem.tanimoto_matrix(Be, B)
        nn = S[:, y == 1].max(axis=1) - S[:, y == 0].max(axis=1)
        bi = E.band_index(S.max(axis=1))
        ext = {"external_table": os.path.basename(a.external), "n_after_removing_training_compounds": int(len(ye)), "pos": int(ye.sum()), "family": best,
               "auroc": fmt(E.auroc(ye, rawe)), "auroc_nn_baseline": fmt(E.auroc(ye, nn)), "bands": {}}
        for b, nm in enumerate(E.BAND_NAMES):
            m = bi == b
            ext["bands"][nm] = {"n": int(m.sum()), "pos": int(ye[m].sum()), "auroc": fmt(E.auroc(ye[m], rawe[m])) if m.sum() > 5 else None, "auroc_nn": fmt(E.auroc(ye[m], nn[m])) if m.sum() > 5 else None}
        res["source_split"] = ext
        print("source split", ext, flush=True)

    # ---- final fit and export (served endpoints only) ---------------------------------------------------------------
    res["versions"] = {"python": platform.python_version()}
    import rdkit, sklearn, lightgbm
    res["versions"].update(rdkit=rdkit.__version__, sklearn=sklearn.__version__, lightgbm=lightgbm.__version__, numpy=np.__version__)
    if status in ("served", "served_gated") or a.export_anyway:
        if status not in ("served", "served_gated"):
            res["decision"]["status_for_export"] = "TEST_ONLY_NOT_SERVED"
        export(a, res, C, B, D, y, groups, smiles, oof, names)
    res["seconds"] = round(time.time() - t0)
    json.dump(res, open(os.path.join(a.out, a.endpoint + ".json"), "w"), indent=1)
    print("written", a.endpoint, res["seconds"], "s", flush=True)


def export(a, res, C, B, D, y, groups, smiles, oof, names):
    best, inner = E.select_family(C, D, y, groups, 0)
    f = E.fit_family(best, C, D, y, 0)
    med, iqr = f["med"], f["iqr"]
    d = os.path.join(a.weights, a.endpoint); os.makedirs(d, exist_ok=True)
    arrays = {"desc_median": med.astype(np.float64), "desc_iqr": iqr.astype(np.float64), "train_bits_packed": chem.pack(B)}
    files = {}
    if f["fam"] == "lr":
        arrays["coef"] = f["coef"]; arrays["intercept"] = f["intercept"]
    elif f["fam"] == "rf":
        for k, v in P.forest_from_sklearn(f["model"]).items():
            arrays["rf_" + k] = v
    else:
        f["model"].booster_.save_model(os.path.join(d, "model.txt"))
        files["model.txt"] = P.sha256_file(os.path.join(d, "model.txt"))
    np.savez_compressed(os.path.join(d, "arrays.npz"), **arrays)
    files["arrays.npz"] = P.sha256_file(os.path.join(d, "arrays.npz"))
    pooled_raw = np.concatenate([oof[s]["model"] for s in oof]); pooled_y = np.concatenate([y for _ in oof])
    ab = E.platt_fit(pooled_raw, pooled_y)
    raw_all = E.predict_family(f, C, D)
    # label canary: the three most confident correct positives and negatives of the fitted model (in-sample; it checks that the files reproduce what was exported)
    cal_all = E.platt_apply(raw_all, ab)
    pos_i = np.argsort(-np.where(y == 1, cal_all, -1))[:3]; neg_i = np.argsort(np.where(y == 0, cal_all, 2))[:3]
    canary = [{"smiles": smiles[i], "label": int(y[i]), "p": round(float(cal_all[i]), 5)} for i in list(pos_i) + list(neg_i)]
    meta = {"endpoint": a.endpoint, "family": f["fam"], "family_name": f["name"], "descriptor_names": names, "files": files, "platt": {"a": ab[0], "b": ab[1]},
            "n_train": int(len(y)), "n_pos": int(y.sum()), "t_clear": res["calls"]["t_clear"], "t_flag": res["calls"]["t_flag"], "status": res["decision"]["status"],
            "gate_min_max_tanimoto": 0.4 if res["decision"]["status"] == "served_gated" else None, "versions": res["versions"], "canary": canary}
    json.dump(meta, open(os.path.join(d, "meta.json"), "w"), indent=1)
    # reload through the serving path and compare with the in-memory model (what the service will do)
    bu = P.Bundle(d)
    got = bu.raw(C[:50], D[:50]); want = raw_all[:50]
    assert np.max(np.abs(got - want)) < 1e-5, ("export mismatch", float(np.max(np.abs(got - want))))
    res["export"] = {"dir": d, "family": f["fam"], "max_abs_diff_reload_vs_memory_first50": float(np.max(np.abs(got - want))), "platt": ab, "files": files}


if __name__ == "__main__":
    main()
