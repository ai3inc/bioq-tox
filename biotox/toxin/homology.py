"""Homology arm: the best MMseqs2 hit of a query to a set of reference sequences.

MMseqs2 (https://github.com/soedinglab/MMseqs2, GPL-3.0) is run as an external program that the user installs; it is not part of this package.
Every number here comes from one search with fixed parameters:

    mmseqs search -s 7.5 -e 1e-3 --max-seqs 500 -a        (the most sensitive preset; alignments with backtrace so that identity is exact)
    identity of a hit    fident  = identical positions / alignment columns
    coverage of a hit    qcov    = aligned part of the query / query length
    ident_q  = fident * qcov     the fraction of the QUERY that is identical to the hit. It is 1.0 for a copy and small for a short local match.

The homology score of a query is the largest ident_q over the reference toxins (0 when there is no hit). The same ident_q to the nearest
TRAINING sequence of either label defines the novelty bands (< 0.30, 0.30-0.60, 0.60-0.90, >= 0.90).
"""
from __future__ import annotations

import os
import shutil
import subprocess
import tempfile

FORMAT = "query,target,fident,alnlen,qcov,tcov,evalue,bits,qlen,tlen"
SEARCH_ARGS = ("-s", "7.5", "-e", "1e-3", "--max-seqs", "500", "-a", "--alignment-mode", "3")
BAND_EDGES = (0.30, 0.60, 0.90)
BAND_NAMES = ("<0.30", "0.30-0.60", "0.60-0.90", ">=0.90")


def band_index(x: float, edges=BAND_EDGES) -> int:
    return int(sum(x >= e for e in edges))


def write_fasta(items, path):
    """items: iterable of (id, sequence)."""
    with open(path, "w") as f:
        for i, s in items:
            f.write(f">{i}\n{s}\n")


def mmseqs_bin(explicit=None) -> str:
    p = explicit or os.environ.get("MMSEQS") or shutil.which("mmseqs")
    if not p:
        raise FileNotFoundError("mmseqs not found: install MMseqs2 or set MMSEQS=/path/to/mmseqs")
    return p


def run(cmd, log=None):
    r = subprocess.run(cmd, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"{' '.join(cmd[:3])} failed ({r.returncode}): {r.stderr[-400:]}")
    return r.stdout


class ReferenceDB:
    """A reference set as an MMseqs2 database (created once, searched many times)."""

    def __init__(self, fasta: str, workdir: str, mmseqs=None, threads: int = 4, index: bool = True):
        self.mm, self.threads, self.dir = mmseqs_bin(mmseqs), threads, workdir
        os.makedirs(workdir, exist_ok=True)
        self.db = os.path.join(workdir, "refdb")
        if not os.path.exists(self.db + ".dbtype"):
            run([self.mm, "createdb", fasta, self.db, "-v", "1"])
            if index:
                run([self.mm, "createindex", self.db, os.path.join(workdir, "tmp_idx"), "--threads", str(threads), "-v", "1"])

    def search(self, queries, keep_dir=None) -> dict:
        """queries: list of (id, sequence). Returns {query id: [hit dicts]} (hits sorted by ident_q, best first)."""
        tmp = tempfile.mkdtemp(prefix="hom-", dir=self.dir)
        try:
            qf, qdb, res, out = (os.path.join(tmp, n) for n in ("q.fa", "qdb", "res", "hits.tsv"))
            write_fasta(queries, qf)
            run([self.mm, "createdb", qf, qdb, "-v", "1"])
            run([self.mm, "search", qdb, self.db, res, os.path.join(tmp, "tmp"), *SEARCH_ARGS, "--threads", str(self.threads), "-v", "1"])
            run([self.mm, "convertalis", qdb, self.db, res, out, "--format-output", FORMAT, "--threads", str(self.threads), "-v", "1"])
            return parse_hits(out)
        finally:
            shutil.rmtree(tmp, ignore_errors=True)


def ReferenceDB_from(rows, workdir, mmseqs=None, threads=4, index=True):
    """A ReferenceDB built from rows (dicts with `accession` and `seq`)."""
    os.makedirs(workdir, exist_ok=True)
    fa = os.path.join(workdir, "ref.fasta")
    write_fasta(((r["accession"], r["seq"]) for r in rows), fa)
    return ReferenceDB(fa, workdir, mmseqs, threads, index)


def parse_hits(path) -> dict:
    hits = {}
    cols = FORMAT.split(",")
    with open(path) as f:
        for ln in f:
            v = ln.rstrip("\n").split("\t")
            if len(v) != len(cols):
                continue
            d = dict(zip(cols, v))
            h = {"target": d["target"], "fident": float(d["fident"]), "qcov": float(d["qcov"]), "tcov": float(d["tcov"]), "evalue": float(d["evalue"]),
                 "bits": float(d["bits"]), "alnlen": int(d["alnlen"]), "qlen": int(d["qlen"]), "tlen": int(d["tlen"])}
            h["ident_q"] = min(1.0, h["fident"] * h["qcov"])
            hits.setdefault(d["query"], []).append(h)
    for q in hits:
        hits[q].sort(key=lambda h: (-h["ident_q"], -h["bits"], h["target"]))
    return hits


def best_per_label(hits: dict, queries, label_of: dict) -> dict:
    """For each query id: best hit overall, best hit to a toxin (label 1), best hit to a non-toxin (label 0). A missing hit is None.
    Tie-break is fixed (ident_q, then bits, then accession) so the output does not depend on the search's thread order."""
    out = {}
    for q in queries:
        hs = hits.get(q, [])
        pick = lambda lab=None: next((h for h in hs if lab is None or label_of.get(h["target"]) == lab), None)
        out[q] = {"any": pick(), "toxin": pick(1), "nontoxin": pick(0)}
    return out


def homology_score(best: dict) -> float:
    h = best["toxin"]
    return h["ident_q"] if h else 0.0


def nearest_neighbour_score(best: dict) -> float:
    """1-NN baseline over both labels: ident_q of the best toxin hit minus ident_q of the best non-toxin hit."""
    t = best["toxin"]["ident_q"] if best["toxin"] else 0.0
    n = best["nontoxin"]["ident_q"] if best["nontoxin"] else 0.0
    return t - n


def novelty(best: dict) -> float:
    """ident_q to the nearest reference sequence of either label (0 when there is no hit)."""
    return best["any"]["ident_q"] if best["any"] else 0.0
