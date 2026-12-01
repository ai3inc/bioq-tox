"""A public set of de novo designed proteins from the RCSB PDB, for one question: how often does a toxin-likeness model call a designed protein a toxin?

Source: RCSB PDB (https://www.rcsb.org, public data, CC0 for the archive). Nothing unpublished is used.

Selection (fixed in code; the date and the entry counts of a run are written to `designed_provenance.json`):
  Q1  struct_keywords.pdbx_keywords  contains_phrase  "DE NOVO PROTEIN"       (the PDB classification for designed proteins)
  Q2  struct_keywords.text           contains_phrase  "de novo design"         (entries classified otherwise, e.g. a design bound to a natural target)
  polymer entities of type Protein whose source organism is "synthetic construct" (taxonomy id 32630): the designed chain, not the natural partner
  36 to 1000 residues, the 20 standard residues only (canonical one-letter code; a chain with X is dropped), identical sequences kept once (earliest release)
  clusters: MMseqs2 easy-cluster at 30% and 90% identity, coverage 0.8 (needs MMseqs2 on PATH)

    python -m biotox.toxin.designed build --out DIR
    PTOX_TOKEN=... python -m biotox.toxin.designed score --dir DIR --base https://ptox-toxin.onpod.ai
"""
from __future__ import annotations

import argparse
import datetime
import json
import os
import shutil
import subprocess
import time
import urllib.error
import urllib.request

AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
LEN_MIN, LEN_MAX = 36, 1000
SYNTHETIC_TAXID = 32630
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
GRAPHQL = "https://data.rcsb.org/graphql"
Q1 = {"type": "terminal", "service": "text", "parameters": {"attribute": "struct_keywords.pdbx_keywords", "operator": "contains_phrase", "value": "DE NOVO PROTEIN"}}
Q2 = {"type": "terminal", "service": "text", "parameters": {"attribute": "struct_keywords.text", "operator": "contains_phrase", "value": "de novo design"}}
GQ = ("query($ids:[String!]!){entries(entry_ids:$ids){rcsb_id rcsb_accession_info{initial_release_date} struct_keywords{pdbx_keywords text} "
      "polymer_entities{rcsb_id entity_poly{pdbx_seq_one_letter_code_can rcsb_entity_polymer_type} rcsb_entity_source_organism{ncbi_scientific_name ncbi_taxonomy_id} "
      "rcsb_polymer_entity{pdbx_description}}}}")
UA = {"User-Agent": "biotox-designed-set/1", "Content-Type": "application/json"}


def _post(url, body, timeout=180):
    return json.loads(urllib.request.urlopen(urllib.request.Request(url, data=json.dumps(body).encode(), headers=UA), timeout=timeout).read())


def search_ids(query) -> list:
    d = _post(SEARCH, {"query": query, "return_type": "entry", "request_options": {"return_all_hits": True}})
    return [x["identifier"] for x in d["result_set"]]


def fetch_entries(ids, batch=100):
    out = []
    for i in range(0, len(ids), batch):
        d = _post(GRAPHQL, {"query": GQ, "variables": {"ids": ids[i:i + batch]}})
        if "errors" in d:
            raise RuntimeError(str(d["errors"])[:300])
        out += d["data"]["entries"]
        time.sleep(0.5)
    return out


def entities(entries, q1_ids=(), q2_ids=()):
    """Flatten GraphQL entries into one row per protein polymer entity."""
    q1, q2 = set(q1_ids), set(q2_ids)
    rows = []
    for e in entries:
        for p in e["polymer_entities"] or []:
            ep = p["entity_poly"]
            if ep["rcsb_entity_polymer_type"] != "Protein":
                continue
            src = p["rcsb_entity_source_organism"] or []
            names = sorted({(s["ncbi_scientific_name"] or "?", s["ncbi_taxonomy_id"]) for s in src}) or [("none", None)]
            seq = ep["pdbx_seq_one_letter_code_can"].replace("\n", "")
            rows.append({"entry": e["rcsb_id"], "entity": p["rcsb_id"], "seq": seq, "len": len(seq),
                         "synthetic": any(t == SYNTHETIC_TAXID or n == "synthetic construct" for n, t in names),
                         "released": e["rcsb_accession_info"]["initial_release_date"][:10], "kw": e["struct_keywords"]["pdbx_keywords"],
                         "q1": e["rcsb_id"] in q1, "q2": e["rcsb_id"] in q2, "desc": (p["rcsb_polymer_entity"] or {}).get("pdbx_description"),
                         "orgs": [n for n, _ in names]})
    return rows


def select(rows):
    """Length, alphabet, synthetic-construct and duplicate rules. Returns (unique rows, counts of what was dropped)."""
    drop = {"not_synthetic_construct": 0, "length_outside_36_1000": 0, "non_standard_residues": 0, "identical_sequence": 0}
    keep = []
    for r in rows:
        if not r["synthetic"]:
            drop["not_synthetic_construct"] += 1
        elif not LEN_MIN <= r["len"] <= LEN_MAX:
            drop["length_outside_36_1000"] += 1
        elif not set(r["seq"]) <= AA:
            drop["non_standard_residues"] += 1
        else:
            keep.append(r)
    seen, uniq = {}, []
    for r in sorted(keep, key=lambda r: (r["released"], r["entity"])):
        if r["seq"] in seen:
            drop["identical_sequence"] += 1
            seen[r["seq"]]["also"].append(r["entity"])
            continue
        r["also"] = []
        seen[r["seq"]] = r
        uniq.append(r)
    for i, r in enumerate(uniq):
        r["id"] = f"d{i:05d}"
    return uniq, drop


def cluster(uniq, workdir, identity, threads=4, mmseqs="mmseqs"):
    d = os.path.join(workdir, f"clu{int(identity * 100)}")
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    fa = os.path.join(workdir, "designed.fasta")
    with open(fa, "w") as f:
        for r in uniq:
            f.write(f">{r['id']}\n{r['seq']}\n")
    subprocess.run([mmseqs, "easy-cluster", fa, f"{d}/c", f"{d}/tmp", "--min-seq-id", str(identity), "-c", "0.8", "--cov-mode", "0", "-v", "1", "--threads", str(threads)],
                   check=True, capture_output=True)
    m = {}
    for ln in open(f"{d}/c_cluster.tsv"):
        a, b = ln.split()
        m[b] = a
    for r in uniq:
        r[f"cl{int(identity * 100)}"] = m[r["id"]]
    return len(set(m.values()))


def build(out_dir, mmseqs="mmseqs"):
    os.makedirs(out_dir, exist_ok=True)
    ids1, ids2 = search_ids(Q1), search_ids(Q2)
    entries = fetch_entries(sorted(set(ids1) | set(ids2)))
    rows = entities(entries, ids1, ids2)
    uniq, drop = select(rows)
    n30, n90 = cluster(uniq, out_dir, 0.3, mmseqs=mmseqs), cluster(uniq, out_dir, 0.9, mmseqs=mmseqs)
    prov = {"source": "RCSB PDB search API + data API (GraphQL)", "date_utc": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "queries": {"Q1": Q1, "Q2": Q2}, "entries_q1": len(ids1), "entries_q2": len(ids2), "entries_union": len(set(ids1) | set(ids2)),
            "protein_entities": len(rows), "dropped": drop, "unique_sequences": len(uniq), "clusters_30": n30, "clusters_90": n90,
            "released_min": min(r["released"] for r in uniq), "released_max": max(r["released"] for r in uniq)}
    json.dump(uniq, open(os.path.join(out_dir, "designed_set.json"), "w"))
    json.dump(prov, open(os.path.join(out_dir, "designed_provenance.json"), "w"), indent=1)
    return prov


def batches(rows, max_seqs=8, max_residues=4500):
    cur, n = [], 0
    for r in rows:
        if cur and (len(cur) == max_seqs or n + r["len"] > max_residues):
            yield cur
            cur, n = [], 0
        cur.append(r)
        n += r["len"]
    if cur:
        yield cur


def score(out_dir, base, token, pause=0.3):
    """Score the set with a running service (sequential, resumable). Writes designed_scores.jsonl: one line per sequence with the service's answer."""
    rows = json.load(open(os.path.join(out_dir, "designed_set.json")))
    path = os.path.join(out_dir, "designed_scores.jsonl")
    done = {json.loads(ln)["id"] for ln in open(path)} if os.path.exists(path) else set()
    todo = [r for r in rows if r["id"] not in done]
    with open(path, "a") as out:
        for b in batches(todo):
            req = urllib.request.Request(base.rstrip("/") + "/score", data=json.dumps({"seqs": [r["seq"] for r in b]}).encode(),
                                         headers={"Authorization": "Bearer " + token, "Content-Type": "application/json", "User-Agent": "biotox-designed-score/1"})
            for attempt in range(6):
                try:
                    resp = json.loads(urllib.request.urlopen(req, timeout=300).read())
                    break
                except urllib.error.HTTPError as e:
                    if e.code not in (503, 429) or attempt == 5:
                        raise
                    time.sleep(10 * (attempt + 1))
            for r, x in zip(b, resp["results"]):
                out.write(json.dumps({"id": r["id"], "registry": resp["model"]["registry"], "res": x}) + "\n")
            out.flush()
            time.sleep(pause)


def main(argv=None):
    ap = argparse.ArgumentParser(prog="biotox.toxin.designed")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("build"); p.add_argument("--out", required=True); p.add_argument("--mmseqs", default="mmseqs")
    p = sub.add_parser("score"); p.add_argument("--dir", required=True); p.add_argument("--base", required=True)
    a = ap.parse_args(argv)
    if a.cmd == "build":
        print(json.dumps(build(a.out, a.mmseqs), indent=1))
    else:
        score(a.dir, a.base, os.environ["PTOX_TOKEN"])


if __name__ == "__main__":
    main()
