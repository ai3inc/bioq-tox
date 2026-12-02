#!/usr/bin/env python3
"""Download PubChem BioAssay tables (public Tox21/NCATS depositions) and the CID -> SMILES map. Run in a pod.
   python fetch_pubchem_assays.py OUTDIR AID [AID ...]"""
import csv, io, json, os, sys, time, urllib.parse, urllib.request
UA = {"User-Agent": "stox-own-data-fetch/1 (public-data research)"}
def get(url, data=None, tries=4, timeout=300):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, data=data, headers=UA)
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return r.read()
        except Exception as e:
            print("  retry", i, type(e).__name__, str(e)[:80], flush=True); time.sleep(3 + 4 * i)
    raise SystemExit("failed " + url)
def main(out, aids):
    os.makedirs(out, exist_ok=True)
    cids = set()
    for aid in aids:
        p = os.path.join(out, f"aid_{aid}.csv")
        if not os.path.exists(p) or os.path.getsize(p) < 1000:
            lo = (int(aid) - 1) // 1000 * 1000 + 1
            zn = "%07d_%07d.zip" % (lo, lo + 999)
            zp = os.path.join(out, "zips", zn)
            if not os.path.exists(zp):
                os.makedirs(os.path.dirname(zp), exist_ok=True)
                # the REST export of a big deposition is refused (HTTP 400); the FTP archive holds 1000 AIDs per zip
                open(zp, "wb").write(get("https://ftp.ncbi.nlm.nih.gov/pubchem/Bioassay/CSV/Data/" + zn, timeout=1800))
            import gzip, zipfile
            with zipfile.ZipFile(zp) as z:
                name = [n for n in z.namelist() if n.endswith("%d.csv.gz" % int(aid))][0]
                open(p, "wb").write(gzip.decompress(z.read(name)))
        rows = list(csv.DictReader(io.StringIO(open(p, encoding="utf-8", errors="replace").read())))
        print(aid, len(rows), "rows;", "columns:", list(rows[0].keys())[:14] if rows else None, flush=True)
        for r in rows:
            c = (r.get("PUBCHEM_CID") or "").strip()
            if c.isdigit():
                cids.add(int(c))
    mp = os.path.join(out, "cid_smiles.csv")
    have = {}
    if os.path.exists(mp):
        for r in csv.DictReader(open(mp)):
            have[int(r["CID"])] = r
    todo = sorted(c for c in cids if c not in have)
    print("CIDs", len(cids), "to fetch", len(todo), flush=True)
    for i in range(0, len(todo), 300):
        chunk = todo[i:i + 300]
        b = get("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/property/CanonicalSMILES,IsomericSMILES,InChIKey/CSV",
                data=urllib.parse.urlencode({"cid": ",".join(map(str, chunk))}).encode())
        for r in csv.DictReader(io.StringIO(b.decode())):
            have[int(r["CID"])] = r
        time.sleep(0.4)
    with open(mp, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["CID", "SMILES", "IsomericSMILES", "InChIKey"])
        for c in sorted(have):
            r = have[c]; w.writerow([c, r.get("CanonicalSMILES") or r.get("ConnectivitySMILES", ""), r.get("IsomericSMILES") or r.get("SMILES", ""), r.get("InChIKey", "")])
    print("cid_smiles rows", len(have))
if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2:])
