#!/usr/bin/env python3
"""Build the labelled endpoint tables (id, smiles, label) from the raw public files. Label rules are written here and in docs/g2_data_survey.md.
Raw inputs (not in git): PubChem Tox21 depositions (CSV), ToxRefDB v1 endpoint matrix (EPA, CC0), CPDB (NLM), CAS->structure map from the PubChem name service.
   python build_tables.py RAW_DIR OUT_DIR"""
import csv, collections, os, re, sys, json
import numpy as np, pandas as pd

RAW, OUT = sys.argv[1], sys.argv[2]
os.makedirs(OUT, exist_ok=True)
summary = {}


def write(name, rows, note):
    with open(os.path.join(OUT, name + ".tsv"), "w", newline="") as f:
        w = csv.writer(f, delimiter="\t"); w.writerow(["id", "smiles", "label"])
        w.writerows(rows)
    n1 = sum(int(r[2]) for r in rows)
    summary[name] = {"n_rows": len(rows), "positives": n1, "negatives": len(rows) - n1, "rule": note}
    print(f"{name}: {len(rows)} rows, {n1} positive ({n1 / max(1, len(rows)):.1%})", flush=True)


cas_smi = {r["cas"]: r["SMILES"] for r in csv.DictReader(open(os.path.join(RAW, "cas_smiles.csv"))) if r["SMILES"]}

# ---- ToxRefDB v1 endpoint matrix (EPA; CC0) -----------------------------------------------------------------------------
m = pd.read_csv(os.path.join(RAW, "toxrefdb", "endpoint_matrix_v1.csv"), low_memory=False)
cols = [c for c in m.columns if c not in ("Unnamed: 0", "X")]
keys = [str(x).split("|") for x in m["X"]]
cas = [k[1] if len(k) > 1 else "" for k in keys]
NOEFFECT = 1e5     # the matrix stores 1,000,000 for "tested, no effect at the tested doses"


def toxref(name, pattern, lel_cut, note, any_effect=False):
    cs = [c for c in cols if re.search(pattern, c)]
    sub = m[cs].apply(pd.to_numeric, errors="coerce")
    tested = sub.notna().any(axis=1).values
    lel = sub.min(axis=1, skipna=True).values
    rows = []
    for i in range(len(m)):
        if not tested[i] or cas[i] not in cas_smi:
            continue
        pos = (lel[i] < NOEFFECT) if any_effect else (lel[i] <= lel_cut)
        rows.append((cas[i], cas_smi[cas[i]], int(pos)))
    write(name, rows, f"{note}; columns matched: {len(cs)}; positive = lowest effect level {'any (< 1e5 mg/kg/day)' if any_effect else '<= %g mg/kg/day' % lel_cut}, negative = tested and no effect at or below it")


toxref("dev_fetal", r"^DEV_(rat|rabbit)_DevelopmentalReproductive_fetal$", 100, "ToxRefDB v1 prenatal developmental studies (rat, rabbit): any fetal finding")
toxref("repro_performance", r"Reproductive(Mating|NonMating|Performance)|OffspringSurvival", 100, "ToxRefDB v1 multi-generation / developmental studies: reproductive performance, non-mating reproductive and offspring-survival findings")
toxref("kidney", r"Urinary_Kidney$", 100, "ToxRefDB v1 subchronic/chronic studies (rat, mouse, dog): kidney findings (weight, gross, pathology)")
toxref("nervous_system", r"(Nervous|Brain)(_|$)", 100, "ToxRefDB v1 subchronic/chronic studies: nervous-tissue findings (weight, pathology); cholinesterase columns excluded")
toxref("haematology", r"(Hematology|BoneMarrow|Blood)(_|$)", 100, "ToxRefDB v1 subchronic/chronic studies: haematology, bone marrow and blood findings")
toxref("thyroid_in_vivo", r"ThyroidGland", 100, "ToxRefDB v1 subchronic/chronic studies: thyroid-gland findings (weight, pathology)")
toxref("neoplastic_toxref", r"PathologyNeoplastic$", 0, "ToxRefDB v1 chronic studies (rat, mouse): neoplastic pathology; ANY effect level counts (used as the external source for the carcinogenicity source split)", any_effect=True)

# ---- CPDB (NLM): carcinogenicity ---------------------------------------------------------------------------------------
d = os.path.join(RAW, "cpdb")
names = pd.read_excel(os.path.join(d, "cpdb.chemname.xls"))
code2cas = dict(zip(names["chemcode"].astype(str), names["cas"].astype(str).str.strip()))
exp = pd.concat([pd.read_excel(os.path.join(d, f))[["chemcode", "species", "td50", "pval"]] for f in ("cpdb.ncintp.xls", "cpdb.lit.xls")])
exp["td50"] = pd.to_numeric(exp["td50"], errors="coerce"); exp["pval"] = pd.to_numeric(exp["pval"], errors="coerce")
rows, amb = [], 0
for code, g in exp.groupby("chemcode"):
    c = code2cas.get(str(code), "")
    if c not in cas_smi:
        continue
    finite = g["td50"] < 1e30
    if (finite & (g["pval"] < 0.05)).any():
        lab = 1
    elif finite.any():
        amb += 1; continue                         # a finite TD50 whose dose-response is not significant: neither carcinogen nor clean negative
    else:
        lab = 0
    rows.append((c, cas_smi[c], lab))
write("carcinogenicity_cpdb", rows, f"CPDB rat/mouse/other chronic bioassays; positive = any experiment with a finite TD50 and p < 0.05; negative = tested and no finite TD50 in any experiment; {amb} chemicals with only non-significant finite TD50 dropped")

# ---- Tox21 depositions in PubChem ---------------------------------------------------------------------------------------
cid_smi = {int(r["CID"]): (r["SMILES"] or r["IsomericSMILES"]) for r in csv.DictReader(open(os.path.join(RAW, "pubchem", "cid_smiles.csv"))) if (r["SMILES"] or r["IsomericSMILES"])}


def tox21_calls(aid):
    """-> {CID: 1 (active) / 0 (inactive)} by majority of the conclusive sample calls; ties and all-inconclusive dropped."""
    votes = collections.defaultdict(lambda: [0, 0])
    for r in csv.DictReader(open(os.path.join(RAW, "pubchem", f"aid_{aid}.csv"), encoding="utf-8", errors="replace")):
        if not r["PUBCHEM_SID"].strip().isdigit() or not r["PUBCHEM_CID"].strip().isdigit():
            continue
        o = r["PUBCHEM_ACTIVITY_OUTCOME"]
        if o == "Active": votes[int(r["PUBCHEM_CID"])][1] += 1
        elif o == "Inactive": votes[int(r["PUBCHEM_CID"])][0] += 1
    return {c: int(v[1] > v[0]) for c, v in votes.items() if v[0] != v[1]}


mmp = tox21_calls(720637)
write("mito_membrane_potential", [(f"CID{c}", cid_smi[c], l) for c, l in mmp.items() if c in cid_smi], "Tox21 qHTS mitochondrial membrane potential (PubChem AID 720637, HepG2): positive = active (either direction); inconclusive dropped")
thy = {a: tox21_calls(a) for a in (743067, 1224895, 1259395)}
allc = set().union(*[set(v) for v in thy.values()])
rows = []
for c in allc:
    labs = [thy[a][c] for a in thy if c in thy[a]]
    if c not in cid_smi:
        continue
    if any(labs): rows.append((f"CID{c}", cid_smi[c], 1))
    elif len(labs) >= 2: rows.append((f"CID{c}", cid_smi[c], 0))
write("thyroid_axis_in_vitro", rows, "Tox21 thyroid-axis cell assays (PubChem AIDs 743067 TR antagonist/GH3.TRE-Luc, 1224895 TSHR agonist, 1259395 TSHR antagonist): positive = active in at least one; negative = inactive in every assay where conclusive (at least 2)")
dt = {a: tox21_calls(a) for a in (743012, 743014, 743015)}
h2 = tox21_calls(1224896)
allc = set(dt[743012]) | set(dt[743014]) | set(dt[743015]) | set(h2)
rows = []
for c in allc:
    if c not in cid_smi: continue
    wt = dt[743012].get(c); mt = [dt[a].get(c) for a in (743014, 743015) if c in dt[a]]; hx = h2.get(c)
    sel = (wt == 0) and any(v == 1 for v in mt)                      # mutant DT40 killed, wild type not
    pos = sel or hx == 1
    neg = (wt == 0 or wt is None) and all(v == 0 for v in mt) and len(mt) >= 1 and (hx == 0 or hx is None) and (wt is not None or hx is not None)
    if pos: rows.append((f"CID{c}", cid_smi[c], 1))
    elif neg: rows.append((f"CID{c}", cid_smi[c], 0))
write("dna_damage_cell", rows, "Tox21 DT40 isogenic lines (AIDs 743012 wild type, 743014 Rev3, 743015 Ku70/Rad54) and H2AX (AID 1224896): positive = mutant line active while wild type inactive, or H2AX active; negative = inactive in all that were conclusive")
for name, cell, aids in (("cytotox_hek293", "HEK293 (human embryonic kidney)", (1224875, 1224881, 1224871)), ("cytotox_hepg2", "HepG2 (human hepatoma)", (1224878, 1224883, 1224879))):
    cc = {a: tox21_calls(a) for a in aids}
    rows = []
    for c in set().union(*[set(v) for v in cc.values()]):
        labs = [cc[a][c] for a in aids if c in cc[a]]
        if c not in cid_smi: continue
        if any(labs): rows.append((f"CID{c}", cid_smi[c], 1))
        elif len(labs) >= 2: rows.append((f"CID{c}", cid_smi[c], 0))
    write(name, rows, f"Tox21 CellTox Green membrane-integrity assay in {cell} cells, AIDs {aids} (24, 32, 40 h): positive = active at any of the three times; negative = inactive at every conclusive time (at least 2)")
for name, aid, what in (("casp3_hepg2", 1347034, "caspase-3/7 activation in HepG2 cells (apoptosis marker)"), ("hdac_inhibition", 1259388, "histone deacetylase inhibition"),
                        ("er_stress_response", 1159519, "endoplasmic-reticulum stress response (ATF6 reporter)"), ("hif1_hypoxia", 1224894, "hypoxia-inducible factor 1 pathway"),
                        ("ap1_signalling", 1159528, "AP-1 signalling pathway"), ("nfkb_signalling", 1159518, "NF-kB signalling pathway"), ("shh_pathway", 1259390, "Sonic-hedgehog pathway agonist mode")):
    calls = tox21_calls(aid)
    write(name, [(f"CID{c}", cid_smi[c], l) for c, l in calls.items() if c in cid_smi], f"Tox21 {what} (PubChem summary AID {aid}): positive = Active (any direction), negative = Inactive, inconclusive dropped, majority over a compound's samples")
json.dump(summary, open(os.path.join(OUT, "tables_summary.json"), "w"), indent=1)
