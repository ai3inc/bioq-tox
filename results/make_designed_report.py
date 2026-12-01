"""Summary of the designed-protein run: reads designed_set.json + designed_scores.jsonl (made by `python -m biotox.toxin.designed build|score`) and writes
results/designed_scores.tsv (one line per sequence, no sequences), results/designed_summary.json and prints the markdown tables used in MODEL_CARD_TOXIN.md.

    python results/make_designed_report.py DIR [OUT_DIR]
"""
import collections
import json
import os
import sys

import numpy as np

D = sys.argv[1]
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.dirname(os.path.abspath(__file__))
S = {r["id"]: r for r in json.load(open(f"{D}/designed_set.json"))}
prov = json.load(open(f"{D}/designed_provenance.json"))
R, regs = {}, set()
for ln in open(f"{D}/designed_scores.jsonl"):
    d = json.loads(ln); R[d["id"]] = d["res"]; regs.add(d["registry"])
assert set(R) == set(S), (len(R), len(S))
ids = sorted(S)
CALLS = ("flag", "unsure", "clear", "out_of_domain")
n = len(ids)
calls = {c: sum(R[i]["call"] == c for i in ids) for c in CALLS}
bands = {b: sum(R[i]["applicability"]["band"] == b for i in ids) for b in ("in", "near", "out")}
sc = np.array([R[i]["score"] for i in ids])
q = dict(zip(("p5", "p25", "p50", "p75", "p90", "p95", "p99", "max"), np.round(np.percentile(sc, [5, 25, 50, 75, 90, 95, 99, 100]), 4).tolist()))
edges = [0, .5, .8, .9, .95, .99, 1.0001]
hist = np.histogram(sc, bins=edges)[0].tolist()
cb = {b: {c: sum(1 for i in ids if R[i]["applicability"]["band"] == b and R[i]["call"] == c) for c in CALLS} for b in bands}
rank = {"clear": 0, "out_of_domain": 0, "unsure": 1, "flag": 2}
cl = collections.defaultdict(list)
for i in ids:
    cl[S[i]["cl30"]].append(i)
worst = collections.Counter(max((R[i]["call"] for i in m), key=lambda k: rank[k]) for m in cl.values())
repc = collections.Counter(R[c]["call"] for c in cl)
LB = (("36-50", 36, 50), ("51-100", 51, 100), ("101-200", 101, 200), ("201-400", 201, 400), ("401-1000", 401, 1000))
bylen = {nm: {"n": sum(lo <= S[i]["len"] <= hi for i in ids), **{c: sum(1 for i in ids if lo <= S[i]["len"] <= hi and R[i]["call"] == c) for c in CALLS}} for nm, lo, hi in LB}
L = np.array([S[i]["len"] for i in ids])
dist = np.array([R[i]["out_of_domain_distance"] for i in ids])
flagged = [i for i in ids if R[i]["call"] == "flag"]
unsure = [i for i in ids if R[i]["call"] == "unsure"]
def nt(i):
    t = R[i]["nearest_toxin"]
    return (t["accession"], t["identity_x_coverage"], t["family"]) if t else (None, None, None)
summary = {"n_sequences": n, "n_clusters_30": len(cl), "n_clusters_90": prov["clusters_90"], "registry": sorted(regs), "calls": calls, "bands": bands, "score_quantiles": q,
           "score_hist": {"edges": edges, "counts": hist}, "call_by_band": cb, "clusters_30_by_worst_call": dict(worst), "cluster_representatives_by_call": dict(repc), "by_length": bylen,
           "length": {"min": int(L.min()), "p25": float(np.percentile(L, 25)), "median": float(np.median(L)), "p75": float(np.percentile(L, 75)), "p95": float(np.percentile(L, 95)), "max": int(L.max())},
           "ood_distance": {"p50": float(np.median(dist)), "p95": float(np.percentile(dist, 95)), "max": float(dist.max())},
           "nearest_toxin_present": sum(1 for i in ids if R[i]["nearest_toxin"]),
           "nearest_toxin_ident_x_cov_ge_0.30": sum(1 for i in ids if R[i]["nearest_toxin"] and R[i]["nearest_toxin"]["identity_x_coverage"] >= 0.30),
           "flagged": [{"entry": S[i]["entry"], "entity": S[i]["entity"], "len": S[i]["len"], "score": R[i]["score"], "band": R[i]["applicability"]["band"], "identity": R[i]["applicability"]["identity"],
                        "nearest_toxin": nt(i)[0], "nearest_toxin_identity_x_coverage": nt(i)[1], "family": nt(i)[2], "description": S[i]["desc"], "cluster30": S[i]["cl30"]} for i in flagged],
           "provenance": prov}
json.dump(summary, open(f"{OUT}/designed_summary.json", "w"), indent=1)
with open(f"{OUT}/designed_scores.tsv", "w") as f:
    f.write("entity\tentry\tlength\treleased\tdescription\tcluster30\tscore\tcall\tband\tidentity\tnearest_toxin\tnearest_toxin_identity_x_coverage\tfamily\n")
    for i in ids:
        a, x, fam = nt(i)
        f.write("\t".join(str(v) for v in (S[i]["entity"], S[i]["entry"], S[i]["len"], S[i]["released"], (S[i]["desc"] or "").replace("\t", " "), S[i]["cl30"], R[i]["score"], R[i]["call"],
                                          R[i]["applicability"]["band"], R[i]["applicability"]["identity"], a or "", x if x is not None else "", fam or "")) + "\n")
print(json.dumps({k: v for k, v in summary.items() if k not in ("flagged", "provenance")}, indent=1))
print("FLAGGED"); [print(x) for x in summary["flagged"]]
print("UNSURE n", len(unsure), "distinct 30% clusters", len({S[i]["cl30"] for i in unsure}))
