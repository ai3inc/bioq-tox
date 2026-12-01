"""Build the training / evaluation table for the protein toxin-likeness model from UniProtKB/Swiss-Prot.

Source: UniProtKB reviewed (Swiss-Prot) entries, https://rest.uniprot.org, CC BY 4.0 (https://www.uniprot.org/help/license).
The download date, UniProt release and the exact query are written to `provenance.json`; nothing here is fetched from anywhere else.

Label: positive = the entry carries the UniProt keyword KW-0800 ("Toxin"); negative = a reviewed entry without it.
That is a natural-toxin label (venom, bacterial, plant, toxin-antitoxin systems ...). It is NOT a measurement of harm to anyone.

Selection (all rules are fixed in code and written down in docs/TOXIN_PREREGISTRATION.md before any test number was computed):
  1. drop fragments, sequences with anything but the 20 standard residues, length outside 36..1000;
  2. drop exact duplicate sequences: the earliest-created entry is kept; a non-toxin whose sequence equals a toxin's is dropped;
  3. negatives are sampled to match the positives, separately for the entries created up to the cutoff and after it: per (taxon group x length
     bin) up to NEG_PER_POS negatives per positive, without replacement, seeded, in three tiers (same group, same super-group, anywhere; length
     always matched). Non-toxin proteins of venomous animals and toxin-producing bacteria are therefore present, as the first-tier hard negatives.
"""
from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import os
import random
import urllib.parse
import urllib.request
from collections import Counter, defaultdict

AAO = "ACDEFGHIKLMNPQRSTVWY"
_AA = frozenset(AAO)
LEN_MIN, LEN_MAX = 36, 1000
TOXIN_KEYWORD = "KW-0800"
NEG_PER_POS = 10
SEED = 20261201
TIME_CUTOFF = "2022-12-31"          # entries created on or before this date: train / validation; on or after 2023-01-01: time test
LENGTH_BINS = (50, 75, 100, 150, 200, 300, 450, 700, 1000)   # inclusive upper edges, the first bin is 36..50

UNIPROT_STREAM = "https://rest.uniprot.org/uniprotkb/stream"
QUERY = "(reviewed:true)"
FIELDS = ("accession,id,reviewed,protein_name,organism_name,organism_id,lineage,lineage_ids,length,sequence,date_created,date_modified,"
          "keyword,keywordid,fragment,sequence_version,version")

# Deepest named clade found in the lineage (scanning from the species upward) gives the taxon group. Venomous animals and toxin-producing
# bacteria have their own groups on purpose: their non-toxin proteins are the hard negatives.
KEY_CLADES = (
    # snakes, other reptiles, amphibians, fish, mammals, birds
    "Serpentes", "Squamata", "Lepidosauria", "Testudines", "Crocodylia", "Aves", "Anura", "Caudata", "Gymnophiona", "Monotremata",
    "Mammalia", "Chondrichthyes", "Actinopterygii", "Chordata",
    # molluscs
    "Conoidea", "Gastropoda", "Cephalopoda", "Bivalvia", "Mollusca",
    # arthropods
    "Scorpiones", "Araneae", "Acari", "Chelicerata", "Hymenoptera", "Lepidoptera", "Coleoptera", "Diptera", "Hemiptera", "Insecta",
    "Crustacea", "Myriapoda", "Arthropoda",
    # other animals
    "Cnidaria", "Porifera", "Echinodermata", "Nematoda", "Platyhelminthes", "Annelida", "Metazoa",
    # plants, fungi, protists
    "Magnoliopsida", "Liliopsida", "Viridiplantae", "Ascomycota", "Basidiomycota", "Fungi", "Apicomplexa", "Alveolata", "Stramenopiles",
    "Amoebozoa", "Euglenozoa", "Eukaryota",
    # bacteria: genera of known toxin producers first, then phyla / classes
    "Clostridium", "Clostridioides", "Bacillus", "Staphylococcus", "Streptococcus", "Listeria", "Enterococcus", "Corynebacterium",
    "Mycobacterium", "Streptomyces", "Escherichia", "Shigella", "Salmonella", "Vibrio", "Yersinia", "Pseudomonas", "Bordetella", "Legionella",
    "Helicobacter", "Klebsiella", "Acinetobacter", "Neisseria", "Campylobacter", "Burkholderia", "Pasteurella", "Aeromonas", "Photorhabdus",
    "Xenorhabdus", "Haemophilus", "Mannheimia", "Actinobacillus", "Treponema", "Chlamydia",
    "Bacillota", "Gammaproteobacteria", "Betaproteobacteria", "Alphaproteobacteria", "Campylobacterota", "Pseudomonadota", "Actinomycetota",
    "Bacteroidota", "Cyanobacteriota", "Spirochaetota", "Bacteria",
    "Archaea", "Viruses",
)
_KEY_SET = frozenset(KEY_CLADES)

# The most specific toxin sub-type keyword wins; this is the "keyword family" the service reports for the nearest known toxin.
FAMILY_RULES = (
    "Voltage-gated sodium channel impairing toxin", "Voltage-gated potassium channel impairing toxin", "Voltage-gated calcium channel impairing toxin",
    "Potassium channel impairing toxin", "Calcium channel impairing toxin", "Chloride channel impairing toxin", "Acetylcholine receptor inhibiting toxin",
    "Postsynaptic neurotoxin", "Presynaptic neurotoxin", "Ion channel impairing toxin", "G protein-coupled receptor impairing toxin",
    "Cardiotoxin", "Myotoxin", "Dermonecrotic toxin", "Hemostasis impairing toxin", "Enterotoxin", "Cytolysis", "Hemolysis", "Neurotoxin",
    "Protein synthesis inhibitor", "Toxin-antitoxin system", "Bacteriocin", "Plant defense", "Antimicrobial", "Virulence",
)


def valid_sequence(s: str, lo: int = LEN_MIN, hi: int = LEN_MAX) -> bool:
    return isinstance(s, str) and lo <= len(s) <= hi and set(s) <= _AA


def length_bin(n: int) -> int:
    for i, e in enumerate(LENGTH_BINS):
        if n <= e:
            return i
    return len(LENGTH_BINS) - 1


def parse_lineage(text: str) -> list:
    """'Eukaryota (domain), Metazoa (kingdom), ...' -> [('Eukaryota','domain'), ...]; the leading 'cellular organisms' is dropped."""
    out = []
    for part in (text or "").split(", "):
        part = part.strip()
        if not part:
            continue
        if part.endswith(")") and " (" in part:
            name, rank = part[:-1].rsplit(" (", 1)
        else:
            name, rank = part, ""
        if name != "cellular organisms":
            out.append((name, rank))
    return out


def taxon_group(lineage: list) -> str:
    for name, _ in reversed(lineage):
        if name in _KEY_SET:
            return name
    return lineage[0][0] if lineage else "unknown"


def family_of(keywords: list) -> str:
    kw = set(keywords)
    for rule in FAMILY_RULES:
        if rule in kw:
            return rule
    return "Toxin"


def sha256_file(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for c in iter(lambda: f.read(1 << 20), b""):
            h.update(c)
    return h.hexdigest()


def fetch_reviewed(out_path: str, query: str = QUERY, fields: str = FIELDS) -> dict:
    """Stream the reviewed entries as gzip'd TSV and return the provenance record (release, date, query, sha256)."""
    import datetime
    url = f"{UNIPROT_STREAM}?query={urllib.parse.quote(query)}&format=tsv&compressed=true&fields={fields}"
    req = urllib.request.Request(url, headers={"User-Agent": "biotox-toxin-data/0.1"})
    with urllib.request.urlopen(req, timeout=600) as r, open(out_path, "wb") as f:
        hdr = dict(r.headers)
        for chunk in iter(lambda: r.read(1 << 20), b""):
            f.write(chunk)
    return {"source": "UniProtKB/Swiss-Prot via https://rest.uniprot.org", "license": "CC BY 4.0", "query": query, "fields": fields, "url": url,
            "uniprot_release": hdr.get("X-UniProt-Release"), "uniprot_release_date": hdr.get("X-UniProt-Release-Date"),
            "download_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "file": out_path, "sha256": sha256_file(out_path), "bytes": os.path.getsize(out_path)}


def read_entries(path: str):
    """Yield one dict per UniProt TSV row (gzip or plain), with the columns this module needs."""
    csv.field_size_limit(10 ** 9)
    op = gzip.open if str(path).endswith(".gz") else open
    with op(path, "rt", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            kws = [k.strip() for k in r["Keywords"].split(";") if k.strip()]
            ids = [k.strip() for k in r["Keyword ID"].split(";") if k.strip()]
            yield {"accession": r["Entry"], "entry_name": r["Entry Name"], "protein_name": r["Protein names"], "organism": r["Organism"],
                   "taxid": r["Organism (ID)"], "lineage": parse_lineage(r["Taxonomic lineage"]), "length": int(r["Length"]), "seq": r["Sequence"],
                   "created": r["Date of creation"], "keywords": kws, "keyword_ids": ids, "fragment": bool(r["Fragment"].strip())}


def filter_entries(entries):
    """Rule 1. Returns (kept, counts of what was dropped and why)."""
    kept, drop = [], Counter()
    for e in entries:
        if e["fragment"]:
            drop["fragment"] += 1
        elif not set(e["seq"]) <= _AA:
            drop["non_standard_residues"] += 1
        elif not LEN_MIN <= e["length"] <= LEN_MAX:
            drop["length_outside_36_1000"] += 1
        else:
            e["label"] = int(TOXIN_KEYWORD in e["keyword_ids"])
            kept.append(e)
    return kept, dict(drop)


def dedupe(entries):
    """Rule 2: identical sequences are kept once (earliest creation date, accession as tie-break); a non-toxin equal to a toxin is dropped."""
    pos_seqs = {e["seq"] for e in entries if e["label"] == 1}
    seen, out, drop = set(), [], Counter()
    for e in sorted(entries, key=lambda e: (e["created"], e["accession"])):
        if e["label"] == 0 and e["seq"] in pos_seqs:
            drop["non_toxin_sequence_equals_a_toxin"] += 1
        elif (e["seq"], e["label"]) in seen:
            drop["exact_duplicate_sequence"] += 1
        else:
            seen.add((e["seq"], e["label"]))
            out.append(e)
    return out, dict(drop)


def supergroup(lineage: list) -> str:
    names = {n for n, _ in lineage}
    for key in ("Metazoa", "Viridiplantae", "Fungi"):
        if key in names:
            return key
    for key, out in (("Eukaryota", "Eukaryota-other"), ("Bacteria", "Bacteria"), ("Archaea", "Archaea"), ("Viruses", "Viruses")):
        if key in names:
            return out
    return "unknown"


def period_of(created: str) -> str:
    return "pre" if created <= TIME_CUTOFF else "post"


def sample_negatives(entries, ratio: int = NEG_PER_POS, seed: int = SEED):
    """Rule 3, done separately for the entries created up to the cutoff (`pre`) and after it (`post`), so that a time test has its own negatives.

    For every (taxon group, length bin) that has positives, up to `ratio` negatives per positive are drawn without replacement, in three tiers:
      tier 1  same taxon group, same length bin   (the hard negatives: a non-toxin from the same kind of organism and the same size)
      tier 2  same super-group (Metazoa, Bacteria, ...), same length bin, when tier 1 ran out
      tier 3  any organism, same length bin, when tier 2 ran out
    Length is matched in every tier. Each selected negative records its tier, so results can be read per tier.
    Returns (matched sample with positives and negatives, report, entries not selected)."""
    for e in entries:
        e["group"] = taxon_group(e["lineage"])
        e["super"] = supergroup(e["lineage"])
        e["lbin"] = length_bin(e["length"])
        e["period"] = period_of(e["created"])
        e["stratum"] = f"{e['group']}|{e['lbin']}"
    chosen, report = [], {}
    for period in ("pre", "post"):
        rng = random.Random(seed + (0 if period == "pre" else 7))
        pos = [e for e in entries if e["label"] == 1 and e["period"] == period]
        neg = sorted((e for e in entries if e["label"] == 0 and e["period"] == period), key=lambda e: e["accession"])
        need = {k: ratio * c for k, c in Counter((e["group"], e["lbin"]) for e in pos).items()}
        sup_of = {e["group"]: e["super"] for e in pos}
        pools = {1: defaultdict(list), 2: defaultdict(list), 3: defaultdict(list)}
        for e in neg:
            pools[1][(e["group"], e["lbin"])].append(e)
            pools[2][(e["super"], e["lbin"])].append(e)
            pools[3][e["lbin"]].append(e)
        taken, tiers = set(), Counter()
        for tier in (1, 2, 3):
            for key in sorted(need):
                if need[key] <= 0:
                    continue
                g, b = key
                pool = pools[tier][(g, b) if tier == 1 else (sup_of[g], b) if tier == 2 else b]
                cand = [e for e in pool if e["accession"] not in taken]
                pick = rng.sample(cand, min(need[key], len(cand)))
                for e in pick:
                    e["tier"] = tier
                    taken.add(e["accession"])
                need[key] -= len(pick)
                tiers[tier] += len(pick)
        for e in pos:
            e["tier"] = 0
        chosen += pos + [e for e in neg if e["accession"] in taken]
        report[period] = {"positives": len(pos), "negatives": len(taken), "tier1": tiers[1], "tier2": tiers[2], "tier3": tiers[3],
                          "shortfall": int(sum(v for v in need.values() if v > 0)),
                          "negatives_per_positive": round(len(taken) / max(len(pos), 1), 2)}
    sel = {e["accession"] for e in chosen}
    return chosen, report, [e for e in entries if e["accession"] not in sel and e["label"] == 0]


COLS = ["accession", "entry_name", "label", "seq", "length", "created", "period", "taxid", "organism", "group", "super", "lbin", "tier", "family", "lineage_names"]


def _row(e):
    fam = family_of(e["keywords"]) if e["label"] else ""
    return [e["accession"], e["entry_name"], e["label"], e["seq"], e["length"], e["created"], e["period"], e["taxid"], e["organism"], e["group"],
            e["super"], e["lbin"], e.get("tier", ""), fam, ";".join(n for n, _ in e["lineage"])]


def _write(path, rows):
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        w.writerow(COLS)
        for e in sorted(rows, key=lambda e: e["accession"]):
            w.writerow(_row(e))


def build(raw_path: str, out_dir: str, provenance: dict | None = None, ratio: int = NEG_PER_POS, seed: int = SEED, background_n: int = 5000):
    """raw UniProt TSV -> dataset.tsv (matched sample, both periods), natural_post.tsv (every entry created after the cutoff, unmatched),
    background.tsv (typical non-toxins created up to the cutoff, not in the matched sample), provenance.json."""
    os.makedirs(out_dir, exist_ok=True)
    entries = list(read_entries(raw_path))
    kept, d1 = filter_entries(entries)
    uniq, d2 = dedupe(kept)
    selected, per_period, rest = sample_negatives(uniq, ratio, seed)
    rest_pre = sorted((e for e in rest if e["period"] == "pre"), key=lambda e: e["accession"])
    background = random.Random(seed + 1).sample(rest_pre, min(background_n, len(rest_pre)))
    natural_post = [e for e in uniq if e["period"] == "post"]
    for e in uniq:
        e.setdefault("tier", "")
    _write(os.path.join(out_dir, "dataset.tsv"), selected)
    _write(os.path.join(out_dir, "natural_post.tsv"), natural_post)
    _write(os.path.join(out_dir, "background.tsv"), background)
    pos = [e for e in selected if e["label"]]
    comp = {}
    for lab, nm in ((1, "positives"), (0, "negatives")):
        comp[nm] = dict(Counter(e["super"] for e in selected if e["label"] == lab).most_common())
    summary = {"entries_read": len(entries), "dropped_rule1": d1, "after_rule1": len(kept), "dropped_rule2": d2, "after_rule2": len(uniq),
               "positives": len(pos), "negatives_selected": len(selected) - len(pos), "negatives_per_positive_target": ratio, "seed": seed,
               "created_cutoff": TIME_CUTOFF, "matched_by_period": per_period, "supergroup_mix": comp,
               "natural_post": {"positives": sum(e["label"] for e in natural_post), "negatives": sum(1 - e["label"] for e in natural_post)},
               "background_non_toxins": len(background),
               "positive_families": dict(Counter(family_of(e["keywords"]) for e in pos).most_common())}
    prov = {**(provenance or {}), "selection": summary, "format": 2}
    with open(os.path.join(out_dir, "provenance.json"), "w") as f:
        json.dump(prov, f, indent=1)
    return prov


def read_dataset(path):
    with open(path, newline="") as f:
        return [dict(r, label=int(r["label"]), length=int(r["length"]), lbin=int(r["lbin"])) for r in csv.DictReader(f, delimiter="\t")]
