"""CPU tests of the protein toxin-likeness subpackage: no GPU, no ESM download, no UniProt download. MMseqs2 tests run when the binary is on PATH (or MMSEQS=...)."""
import gzip
import json
import os
import shutil
import tempfile

import numpy as np
import pytest

from biotox.heads import FlatForest, LogisticHead, flatten_forests
from biotox.toxin import data as D
from biotox.toxin import evaluate as E
from biotox.toxin import homology as H
from biotox.toxin import splits as S
from biotox.toxin.grids import ECDF, apply_knots, knots_of
from biotox.toxin.score import ToxinModel, applicability, verify_manifest

AA = "ACDEFGHIKLMNPQRSTVWY"
rng = np.random.default_rng(3)


def rseq(n):
    return "".join(rng.choice(list(AA), n))


# ---------------------------------------------------------------- data
def test_lineage_and_taxon_group():
    lin = D.parse_lineage("cellular organisms (no rank), Eukaryota (domain), Metazoa (kingdom), Chordata (phylum), Squamata (order), Serpentes (suborder), Elapidae (family)")
    assert lin[0] == ("Eukaryota", "domain") and ("Serpentes", "suborder") in lin
    assert D.taxon_group(lin) == "Serpentes"                       # the deepest named clade wins
    assert D.supergroup(lin) == "Metazoa"
    bact = D.parse_lineage("Bacteria (domain), Bacillota (phylum), Clostridia (class), Clostridium (genus)")
    assert D.taxon_group(bact) == "Clostridium"


def test_family_priority():
    assert D.family_of(["Toxin", "Neurotoxin", "Voltage-gated sodium channel impairing toxin"]) == "Voltage-gated sodium channel impairing toxin"
    assert D.family_of(["Toxin"]) == "Toxin"
    assert D.family_of(["Toxin", "Cytolysis", "Virulence"]) == "Cytolysis"


@pytest.mark.parametrize("s,ok", [("A" * 36, True), ("A" * 35, False), ("A" * 1000, True), ("A" * 1001, False), ("A" * 40 + "X", False), ("a" * 40, False)])
def test_valid_sequence(s, ok):
    assert D.valid_sequence(s) is ok


def entry(i, label, created, group="Serpentes", length=80, seq=None):
    return {"accession": f"P{i:05d}", "entry_name": f"E{i}", "seq": seq or rseq(length), "length": length, "created": created, "label": label, "taxid": "1", "organism": "x",
            "lineage": [("Eukaryota", "domain"), ("Metazoa", "kingdom"), (group, "clade")], "keywords": ["Toxin"] if label else [], "keyword_ids": ["KW-0800"] if label else [], "fragment": False}


def synthetic():
    es, k = [], 0
    for period, date in (("pre", "2015-01-01"), ("post", "2024-01-01")):
        for g in ("Serpentes", "Bacillus", "Mammalia"):
            for lab, n in ((1, 6 if g != "Mammalia" else 0), (0, 70)):
                for _ in range(n):
                    k += 1; es.append(entry(k, lab, date, g, int(rng.integers(40, 90))))
    return es


def test_dedupe_keeps_earliest_and_drops_conflicts():
    a = entry(1, 1, "2010-01-01", seq="A" * 40); b = entry(2, 1, "2020-01-01", seq="A" * 40); c = entry(3, 0, "2012-01-01", seq="A" * 40); d = entry(4, 0, "2012-01-01", seq="C" * 40)
    out, drop = D.dedupe([a, b, c, d])
    assert [e["accession"] for e in out] == ["P00001", "P00004"]
    assert drop == {"exact_duplicate_sequence": 1, "non_toxin_sequence_equals_a_toxin": 1}


def test_sampling_is_matched_tiered_deterministic_and_period_separate():
    es = synthetic()
    chosen, rep, rest = D.sample_negatives([dict(e) for e in es], ratio=5, seed=1)
    pos = [e for e in chosen if e["label"] == 1]
    assert len(pos) == sum(e["label"] for e in es)                      # every positive is kept
    for period in ("pre", "post"):
        neg = [e for e in chosen if e["label"] == 0 and e["period"] == period]
        assert len(neg) <= 5 * sum(1 for e in pos if e["period"] == period)
        assert rep[period]["negatives"] == len(neg)
    tier1 = [e for e in chosen if e["label"] == 0 and e["tier"] == 1]
    assert tier1 and all(e["group"] in ("Serpentes", "Bacillus") for e in tier1)       # tier 1 = same taxon group as a positive
    # length bins are matched in every tier
    pos_bins = {(e["period"], e["lbin"]) for e in pos}
    assert all((e["period"], e["lbin"]) in pos_bins for e in chosen if e["label"] == 0)
    again, _, _ = D.sample_negatives([dict(e) for e in reversed(es)], ratio=5, seed=1)    # the input order does not matter
    assert sorted(e["accession"] for e in again) == sorted(e["accession"] for e in chosen)
    assert not {e["accession"] for e in rest} & {e["accession"] for e in chosen}


# ---------------------------------------------------------------- splits
def test_folds_are_deterministic_and_whole_clusters():
    reps = [f"R{i}" for i in range(2000)]
    f = [S.fold_of(r, 5) for r in reps]
    assert f == [S.fold_of(r, 5) for r in reps]
    share = {k: f.count(k) / len(f) for k in ("train", "val", "test")}
    assert abs(share["train"] - 0.70) < 0.04 and abs(share["val"] - 0.15) < 0.03 and abs(share["test"] - 0.15) < 0.03
    rows = [{"accession": f"a{i}"} for i in range(6)]
    S.assign(rows, {f"a{i}": ("R1" if i < 3 else "R2") for i in range(6)}, 5)
    assert len({r["fold"] for r in rows[:3]}) == 1 and len({r["fold"] for r in rows[3:]}) == 1


# ---------------------------------------------------------------- homology
def test_parse_hits_and_best_per_label(tmp_path):
    p = tmp_path / "h.tsv"
    p.write_text("q1\tT1\t0.50\t100\t1.0\t0.9\t1e-30\t200\t100\t110\n"
                 "q1\tN1\t0.90\t40\t0.4\t0.9\t1e-10\t90\t100\t44\n"
                 "q1\tT2\t0.50\t100\t1.0\t0.9\t1e-30\t190\t100\t110\n"
                 "q2\tN1\t0.30\t50\t0.5\t0.5\t1e-3\t30\t100\t100\n")
    hits = H.parse_hits(str(p))
    assert abs(hits["q1"][0]["ident_q"] - 0.5) < 1e-9 and hits["q1"][0]["target"] == "T1"      # the tie goes to the higher bit score
    best = H.best_per_label(hits, ["q1", "q2", "q3"], {"T1": 1, "T2": 1, "N1": 0})
    assert best["q1"]["toxin"]["target"] == "T1" and best["q1"]["nontoxin"]["target"] == "N1" and best["q1"]["any"]["target"] == "T1"
    assert H.homology_score(best["q1"]) == 0.5 and H.homology_score(best["q2"]) == 0.0 and best["q3"]["any"] is None
    assert abs(H.nearest_neighbour_score(best["q1"]) - (0.5 - 0.36)) < 1e-9
    assert H.novelty(best["q3"]) == 0.0


@pytest.mark.parametrize("x,b", [(0.0, 0), (0.29, 0), (0.30, 1), (0.59, 1), (0.60, 2), (0.89, 2), (0.90, 3), (1.0, 3)])
def test_band_index(x, b):
    assert H.band_index(x) == b


@pytest.mark.skipif(not (shutil.which("mmseqs") or os.environ.get("MMSEQS")), reason="MMseqs2 not installed")
def test_mmseqs_round_trip():
    ref = [("T1", rseq(120)), ("N1", rseq(150)), ("T2", rseq(90))]
    wd = tempfile.mkdtemp()
    try:
        fa = os.path.join(wd, "ref.fa"); H.write_fasta(ref, fa)
        db = H.ReferenceDB(fa, os.path.join(wd, "db"), threads=1, index=False)
        q = ref[0][1]
        hits = db.search([("q", q), ("noise", rseq(100))])
        assert hits["q"][0]["target"] == "T1" and hits["q"][0]["fident"] > 0.99 and hits["q"][0]["ident_q"] > 0.99
    finally:
        shutil.rmtree(wd, ignore_errors=True)


# ---------------------------------------------------------------- evaluation
def test_auroc_ties_and_threshold():
    y = np.array([0, 0, 1, 1]); s = np.array([0.1, 0.5, 0.5, 0.9])
    assert E.auroc(y, s) == pytest.approx(0.875)
    neg = np.linspace(0, 1, 101)
    t = E.threshold_at_fpr(neg, 0.05)
    assert (neg >= t).mean() <= 0.05 + 1e-9 and (neg >= t).mean() >= 0.04


def test_cluster_bootstrap_interval_is_wider_than_naive_when_clusters_are_large():
    y = np.repeat([1, 0], 100); s = np.r_[np.repeat(rng.normal(1, 1, 10), 10), np.repeat(rng.normal(0, 1, 10), 10)]
    big = np.r_[np.repeat(np.arange(10), 10), np.repeat(np.arange(10, 20), 10)]
    small = np.arange(200)
    lo1, hi1 = E.Bootstrap(big, 300).ci(E.auroc, y, s)
    lo2, hi2 = E.Bootstrap(small, 300).ci(E.auroc, y, s)
    assert (hi1 - lo1) > (hi2 - lo2)


def test_band_table_structure_and_paired_difference():
    n = 400
    y = (rng.uniform(size=n) < 0.3).astype(int)
    good = y + rng.normal(0, 0.5, n); weak = rng.normal(size=n)
    ident = rng.uniform(0, 1, n); cl = np.arange(n) // 2
    t = E.band_table(y, {"good": good, "weak": weak}, ident, cl, {"good": {"fpr1": 1.5}}, B=100, reference="weak")
    assert set(t) == {"all", *H.BAND_NAMES}
    a = t["all"]
    assert a["good"]["auroc"] > 0.8 and a["weak"]["auroc"] < 0.65 and a["good"]["auroc_minus_weak"]["excludes_zero"]
    assert "recall_fpr1" in a["good"] and a["interval_claim"] is True
    tiny = E.band_table(np.r_[np.ones(3), np.zeros(30)].astype(int), {"x": rng.normal(size=33)}, np.full(33, 0.1), np.arange(33), B=50)
    assert tiny["<0.30"]["interval_claim"] is False and "auroc_ci" not in tiny["<0.30"]["x"]      # too few positives: no interval claim


def test_within_group_macro_skips_small_groups():
    y = np.r_[np.ones(12), np.zeros(12), np.ones(2), np.zeros(30)].astype(int)
    g = np.array(["a"] * 24 + ["b"] * 32)
    s = np.r_[np.linspace(1, 2, 12), np.linspace(0, 1, 12), rng.normal(size=32)]
    r = E.within_group_macro(y, {"x": s}, g)
    assert [x["group"] for x in r["groups"]] == ["a"] and r["macro_auroc"]["x"] > 0.9


def test_ecdf_and_knots_are_monotone_and_close():
    ref = np.r_[np.zeros(50), rng.normal(size=450)]
    f = ECDF(ref); k = knots_of(ref)
    v = np.linspace(-3, 3, 200)
    a, b = f(v), apply_knots(k, v)
    assert np.all(np.diff(a) >= -1e-12) and np.all(np.diff(b) >= -1e-9) and np.abs(a - b).max() < 0.02
    assert f(np.array([0.0]))[0] == pytest.approx((np.searchsorted(np.sort(ref), 0, "left") + np.searchsorted(np.sort(ref), 0, "right")) / 2 / len(ref))


# ---------------------------------------------------------------- the scoring class, with a stand-in embedder and a stand-in search
class FakeDB:
    def __init__(self, hits): self.hits = hits
    def search(self, queries): return {q: self.hits.get(s, []) for q, s in queries}


def tiny_model(d, rule=None):
    rule = rule or {"family": "LR", "params": {"C": 0.01}}
    LogisticHead(np.zeros(1280), np.ones(1280), np.r_[np.ones(10), np.zeros(1270)], -5.0).save(os.path.join(d, "lr_head.npz"))
    np.savez(os.path.join(d, "grids.npz"), final=np.linspace(-10, 10, 2001), grid_h=np.linspace(0, 1, 101), grid_l=np.linspace(-10, 10, 101))
    np.savez(os.path.join(d, "ood.npz"), mu=np.zeros(1280, np.float32), precision=np.eye(1280, dtype=np.float32))
    cfg = {"rule": rule, "thresholds": {"flag_score": 0.99, "unsure_score": 0.95, "ood_distance": 60.0}, "esm": {"model": "x", "revision": "y", "layer": 33}}
    json.dump(cfg, open(os.path.join(d, "config.json"), "w"))
    with gzip.open(os.path.join(d, "ref_meta.tsv.gz"), "wt") as f:
        f.write("accession\tlabel\tfamily\tgroup\tcreated\nT1\t1\tNeurotoxin\tSerpentes\t2010-01-01\nN1\t0\t\tMammalia\t2011-01-01\n")
    files = {n: __import__("hashlib").sha256(open(os.path.join(d, n), "rb").read()).hexdigest() for n in sorted(os.listdir(d)) if n != "MANIFEST.json"}
    json.dump({"files": files}, open(os.path.join(d, "MANIFEST.json"), "w"))


def test_toxin_model_end_to_end_with_stand_ins(tmp_path):
    d = str(tmp_path); tiny_model(d)
    verify_manifest(d)
    seqs = [rseq(60), rseq(60), rseq(60)]
    hit = {"target": "T1", "fident": 0.8, "qcov": 0.9, "tcov": 0.9, "evalue": 1e-20, "bits": 100.0, "alnlen": 54, "qlen": 60, "tlen": 60, "ident_q": 0.72}
    hit_n = dict(hit, target="N1", ident_q=0.2, fident=0.3, qcov=0.7)
    db = FakeDB({seqs[0]: [hit, hit_n], seqs[1]: [hit_n], seqs[2]: []})

    def embed(ss):
        X = np.zeros((len(ss), 1280), np.float32)
        X[0, :10] = 3.0                      # sequence 0: a strong toxin-like embedding; sequence 1: nothing; sequence 2: far from everything
        X[2, :] = 100.0
        return X
    m = ToxinModel(d, embed=embed, db=db, check=True)
    out = m.score(seqs)
    assert out[0]["call"] == "flag" and out[0]["nearest_toxin"]["accession"] == "T1" and out[0]["nearest_toxin"]["family"] == "Neurotoxin"
    assert out[0]["applicability"]["band"] == "in" and out[0]["applicability"]["nearest_label"] == "toxin"
    assert out[1]["call"] == "clear" and out[1]["nearest_toxin"] is None and out[1]["applicability"] == {"band": "out", "identity": 0.2, "nearest_label": "non_toxin"}
    assert out[2]["call"] == "out_of_domain" and out[2]["applicability"]["nearest_label"] == "none"
    assert all(0.0 <= r["score"] <= 1.0 for r in out)
    with pytest.raises(ValueError):
        m.score(["ACDE"])


def test_a_corrupted_model_file_is_refused(tmp_path):
    d = str(tmp_path); tiny_model(d)
    with open(os.path.join(d, "lr_head.npz"), "ab") as f:
        f.write(b"x")
    with pytest.raises(ValueError):
        verify_manifest(d)


def test_model_files_hold_no_pickles(tmp_path):
    d = str(tmp_path); tiny_model(d)
    for n in os.listdir(d):
        if n.endswith(".npz"):
            np.load(os.path.join(d, n), allow_pickle=False)           # raises if an array needs pickle


@pytest.mark.parametrize("x,band", [(1.0, "in"), (0.6, "in"), (0.59, "near"), (0.3, "near"), (0.29, "out"), (0.0, "out")])
def test_applicability_bands(x, band):
    assert applicability(x) == band


# ---------------------------------------------------------------- designed-protein set (offline parts)
def _gq_entry(i, seqs, kw="DE NOVO PROTEIN", org=("synthetic construct", 32630), typ="Protein", date="2024-05-01T00:00:00Z"):
    return {"rcsb_id": f"{i:04d}", "rcsb_accession_info": {"initial_release_date": date}, "struct_keywords": {"pdbx_keywords": kw, "text": ""},
            "polymer_entities": [{"rcsb_id": f"{i:04d}_{k + 1}", "entity_poly": {"pdbx_seq_one_letter_code_can": s, "rcsb_entity_polymer_type": typ},
                                  "rcsb_entity_source_organism": [{"ncbi_scientific_name": org[0], "ncbi_taxonomy_id": org[1]}], "rcsb_polymer_entity": {"pdbx_description": "x"}}
                                 for k, s in enumerate(seqs)]}


def test_designed_selection_rules():
    from biotox.toxin import designed as Dz
    a, b = "A" * 50, "C" * 60
    entries = [_gq_entry(1, [a, "A" * 30]),                                       # one fine chain, one too short
               _gq_entry(2, [a], date="2020-01-01T00:00:00Z"),                  # identical sequence, earlier release: this one is kept
               _gq_entry(3, ["G" * 40 + "X"]),                                   # non-standard residue
               _gq_entry(4, [b], org=("Homo sapiens", 9606)),                    # a natural partner chain
               _gq_entry(5, ["ACGT" * 5], typ="DNA"),                            # not a protein
               _gq_entry(6, ["W" * 1001]),                                       # too long
               _gq_entry(7, ["Y" * 36]), _gq_entry(8, ["Y" * 1000])]             # the two edges
    rows = Dz.entities(entries, q1_ids=["0001", "0002"])
    uniq, drop = Dz.select(rows)
    assert sorted(r["len"] for r in uniq) == [36, 50, 1000]
    keep = next(r for r in uniq if r["seq"] == a)
    assert keep["entry"] == "0002" and keep["also"] == ["0001_1"] and keep["q1"] is True
    assert drop == {"not_synthetic_construct": 1, "length_outside_36_1000": 2, "non_standard_residues": 1, "identical_sequence": 1}
    assert sorted(r["id"] for r in uniq) == ["d00000", "d00001", "d00002"]


def test_designed_batches_respect_both_caps():
    from biotox.toxin import designed as Dz
    rows = [{"len": 100, "id": i} for i in range(20)]
    bs = list(Dz.batches(rows))
    assert all(len(b) <= 8 and sum(r["len"] for r in b) <= 4500 for b in bs) and sum(len(b) for b in bs) == 20
    big = [{"len": 1000, "id": i} for i in range(9)]
    bs = list(Dz.batches(big))
    assert all(sum(r["len"] for r in b) <= 4500 for b in bs) and [len(b) for b in bs] == [4, 4, 1]
