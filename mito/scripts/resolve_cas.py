#!/usr/bin/env python3
"""CAS number -> structure through the PubChem name service (public data). Run in a pod. Resumable.
   python resolve_cas.py cas_list.txt out.csv"""
import csv, json, os, sys, time, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
UA = {"User-Agent": "stox-own-data-fetch/1 (public-data research)"}
def one(cas):
    url = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/%s/property/CanonicalSMILES,InChIKey/JSON" % urllib.parse.quote(cas)
    for i in range(4):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=60) as r:
                props = json.loads(r.read())["PropertyTable"]["Properties"]
            ks = {p.get("InChIKey", "")[:14] for p in props}
            p = props[0]
            return cas, p.get("CID"), p.get("CanonicalSMILES") or p.get("ConnectivitySMILES") or "", p.get("InChIKey", ""), len(ks)
        except urllib.error.HTTPError as e:
            if e.code == 404: return cas, "", "", "", 0
            time.sleep(2 + 3 * i)
        except Exception:
            time.sleep(2 + 3 * i)
    return cas, "", "", "ERR", 0
def main(src, out):
    cas = [l.strip() for l in open(src) if l.strip()]
    done = {}
    if os.path.exists(out):
        for r in csv.DictReader(open(out)):
            if r["InChIKey"] != "ERR": done[r["cas"]] = r
    todo = [c for c in cas if c not in done]
    print(len(cas), "cas;", len(todo), "to resolve", flush=True)
    with ThreadPoolExecutor(3) as ex, open(out, "a" if done else "w", newline="") as f:
        w = csv.writer(f)
        if not done: w.writerow(["cas", "CID", "SMILES", "InChIKey", "n_connectivity_variants"])
        for i, r in enumerate(ex.map(one, todo)):
            w.writerow(r); f.flush()
            if i % 200 == 0: print(i, flush=True)
            time.sleep(0.1)
if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
