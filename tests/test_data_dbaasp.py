"""The DBAASP label rule, on synthetic records only (the repository ships no DBAASP data)."""
import json

import pytest

from biotox.data_dbaasp import (RESIDUE_MASS, WATER, harvest_cytotoxicity, harvest_hemolysis, is_50_percent_cytotoxicity,
                                iter_records, label_rows, lysis_percent, peptide_mass, reference_sequences, to_uM,
                                write_training_tsv)
from biotox.train import read_training

SEQ = "AAAAA"                      # mass 5 * 71.0788 + 18.01528 = 373.40928 Da


def act(activity, unit="µM", lysis="50% Hemolysis", group=None, cell="Human erythrocytes"):
    return {"activity": activity, "unit": {"name": unit} if isinstance(unit, str) else unit,
            "activityMeasureForLysisValue": lysis, "activityMeasureForLysisGroup": group,
            "targetCell": {"name": cell}}


def rec(seq, *acts):
    return {"sequence": seq, "hemoliticCytotoxicActivities": list(acts)}


def test_mass_of_a_known_peptide():
    assert peptide_mass(SEQ) == pytest.approx(5 * RESIDUE_MASS["A"] + WATER)
    assert peptide_mass(SEQ) == pytest.approx(373.40928, abs=1e-4)


def test_ug_per_ml_is_converted_with_the_peptides_own_mass():
    # 37.340928 ug/ml of a 373.40928 g/mol peptide is exactly 100 uM
    assert to_uM(37.340928, "µg/ml", SEQ) == pytest.approx(100.0, rel=1e-6)
    # the 1000x fault of the earlier label set (v * 1e6 / M) would have said 100,000 uM here
    assert to_uM(100.0, "µg/ml", SEQ) == pytest.approx(267.80, abs=0.01)
    assert to_uM(100.0, "μg/ml", SEQ) == to_uM(100.0, "µg/ml", SEQ)        # U+03BC and U+00B5 spellings agree
    assert to_uM(100.0, {"name": "ug/ml"}, SEQ) == pytest.approx(267.80, abs=0.01)


def test_molar_units():
    assert to_uM(5, "µM", SEQ) == 5
    assert to_uM(5, "μM", SEQ) == 5
    assert to_uM(250, "nM", SEQ) == pytest.approx(0.25)
    assert to_uM(0.2, "mM", SEQ) == pytest.approx(200.0)


@pytest.mark.parametrize("unit", [None, "", "mg/kg", "ppm", "%", "mg/ml", "uM/ml", {"name": None}])
def test_units_that_are_not_understood_are_dropped(unit):
    assert to_uM(10, unit, SEQ) is None


@pytest.mark.parametrize("value", [0, -3, 1111111.0, "n/a", None, float("nan")])
def test_values_that_are_not_measurements_are_dropped(value):
    assert to_uM(value, "µM", SEQ) is None


def test_ug_per_ml_needs_a_standard_sequence():
    assert to_uM(10, "µg/ml", "AAXAA") is None


def test_lysis_percent_reads_the_value_then_the_group():
    assert lysis_percent("50% Hemolysis") == 50.0
    assert lysis_percent("10% Hemolysis") == 10.0
    assert lysis_percent("-", "50-60% Hemolysis") == 55.0
    assert lysis_percent("", "50-60% Hemolysis") == 55.0
    assert lysis_percent("10% Hemolysis", "50-60% Hemolysis") == 10.0     # an explicit value wins over the group
    assert lysis_percent("-", None) is None
    assert lysis_percent("IC50", "IC50") is None
    assert lysis_percent(">50% Hemolysis") is None and lysis_percent("<50% Hemolysis") is None   # inequality: not a 50% point


def test_only_50_percent_lysis_rows_are_kept():
    r = rec(SEQ,
            act(10, lysis="50% Hemolysis"),
            act(99, lysis="10% Hemolysis"),                       # a 10% point says nothing about the HC50
            act(99, lysis="5% Hemolysis"),
            act(99, lysis="100% Hemolysis"),
            act(99, lysis="<5% Hemolysis"),
            act(99, lysis=">50% Hemolysis"),
            act(20, lysis="-", group="50-60% Hemolysis"),         # only the group is stated: 50-60%
            act(99, lysis="-", group="10-20% Hemolysis"),
            act(30, lysis="48% Hemolysis"),                       # inside the 45-55 window
            act(99, lysis="60% Hemolysis"))
    assert sorted(harvest_hemolysis([r])[SEQ]) == [10, 20, 30]


def test_only_human_erythrocytes_count():
    r = rec(SEQ, act(10), act(11, cell="Mouse erythrocytes"), act(12, cell="Sheep erythrocytes"),
            act(13, cell="Human keratinocytes HaCat"), act(14, cell="Human PBMC"), act(15, cell="Human red blood cells"))
    assert sorted(harvest_hemolysis([r])[SEQ]) == [10, 15]


def test_replicates_are_pooled_by_median_and_label_follows_the_median():
    recs = [rec(SEQ, act(20), act(50)), rec(SEQ, act(400))]               # median 50 -> positive; the minimum would say 20
    rows = label_rows(harvest_hemolysis(recs))
    assert rows == [(SEQ, 1, 3.0, 3, 50.0)]
    recs = [rec("KKKKK", act(50), act(200), act(300))]                    # median 200 -> negative; the minimum would say 50
    (s, y, w, n, med), = label_rows(harvest_hemolysis(recs))
    assert (y, n, med) == (0, 3, 200.0)


def test_label_cutoff_is_inclusive_at_100_uM():
    rows = {s: y for s, y, *_ in label_rows({"AAAAA": [100.0], "CCCCC": [100.0001], "DDDDD": [99.9999]})}
    assert rows == {"AAAAA": 1, "CCCCC": 0, "DDDDD": 1}


def test_weight_is_min_n_4():
    rows = label_rows({"AAAAA": [1.0], "CCCCC": [1.0] * 2, "DDDDD": [1.0] * 4, "EEEEE": [1.0] * 9})
    assert [r[2] for r in rows] == [1.0, 2.0, 4.0, 4.0]


def test_ug_per_ml_and_uM_replicates_are_mixed_correctly():
    # 37.340928 ug/ml = 100 uM; with 90 uM and 130 uM the median is 100 -> positive
    recs = [rec(SEQ, act(37.340928, "µg/ml"), act(90), act(130))]
    (s, y, w, n, med), = label_rows(harvest_hemolysis(recs))
    assert (y, n) == (1, 3) and med == pytest.approx(100.0)


@pytest.mark.parametrize("seq", ["AAXAA", "AAAAB", "AAAAU", "AAAAO", "AAAAZ", "AAA*A", "AAAA", "A" * 121, "AA AA", "", None])
def test_sequences_with_non_standard_residues_or_bad_length_are_dropped(seq):
    assert harvest_hemolysis([rec(seq, act(10))]) == {}


def test_lowercase_sequences_are_upper_cased_and_length_bounds_are_inclusive():
    assert list(harvest_hemolysis([rec("aaaaa", act(10))])) == ["AAAAA"]
    assert list(harvest_hemolysis([rec("A" * 120, act(10))])) == ["A" * 120]
    assert harvest_hemolysis([rec("A" * 120, act(10))], max_len=50) == {}


def test_a_peptide_with_no_usable_measurement_has_no_row():
    assert label_rows(harvest_hemolysis([rec(SEQ, act(10, unit="mg/kg"), act(5, lysis="10% Hemolysis"))])) == []
    assert harvest_hemolysis([{"sequence": SEQ}]) == {}                    # a record without any activity list
    assert harvest_hemolysis([rec(SEQ, "not a dict", None)]) == {}


def test_the_alternate_spelling_of_the_activity_list_is_read():
    r = {"sequence": SEQ, "hemolyticCytotoxicActivities": [act(10)]}
    assert harvest_hemolysis([r]) == {SEQ: [10.0]}


def test_file_formats_and_the_training_table(tmp_path):
    recs = [rec("AAAAA", act(10)), rec("CCCCC", act(500)), rec("KKKKK", act(30), act(60))]
    wrapped = tmp_path / "a.jsonl"
    wrapped.write_text("\n".join(json.dumps({"id": i, "rec": r}) for i, r in enumerate(recs)) + "\n\n")
    bare = tmp_path / "b.jsonl"
    bare.write_text("\n".join(json.dumps(r) for r in recs) + "\n")
    lst = tmp_path / "c.json"
    lst.write_text(json.dumps(recs))
    cont = tmp_path / "d.json"
    cont.write_text(json.dumps({"data": recs, "totalCount": 3}, indent=1))
    one = tmp_path / "e.json"
    one.write_text(json.dumps(recs[0], indent=2))
    damaged = tmp_path / "f.jsonl"
    damaged.write_text(json.dumps(recs[0]) + "\n{not json\n" + json.dumps(recs[1]) + "\n")
    want = {"AAAAA": [10.0], "CCCCC": [500.0], "KKKKK": [30.0, 60.0]}
    for p in (wrapped, bare, lst, cont):
        assert harvest_hemolysis(iter_records(p)) == want, p.name
    assert harvest_hemolysis(iter_records(one)) == {"AAAAA": [10.0]}
    assert harvest_hemolysis(iter_records(damaged)) == {"AAAAA": [10.0], "CCCCC": [500.0]}

    tsv = tmp_path / "train.tsv"
    write_training_tsv(label_rows(want), tsv)
    seqs, y, w = read_training(str(tsv))                                    # the file `biotox train` reads
    assert seqs == ["AAAAA", "CCCCC", "KKKKK"] and list(y) == [1, 0, 1] and list(w) == [1.0, 1.0, 2.0]


def test_reference_population_excludes_training_rows_and_is_unlabelled():
    recs = [rec("AAAAA", act(10)), {"sequence": "CCCCC"}, {"sequence": "CCCCC"}, {"sequence": "DDDDD"}, {"sequence": "AXAAA"},
            {"sequence": "EEEE"}, {"sequence": ""}, {}]
    assert reference_sequences(recs, exclude=["AAAAA"]) == ["CCCCC", "DDDDD"]


# ---- cytotoxicity (human nucleated cells, 50% effect only)

def cact(activity, value="IC50", group=None, cell="Human embryonic kidney HEK293 cells", unit="µM"):
    return act(activity, unit=unit, lysis=value, group=group, cell=cell)


@pytest.mark.parametrize("value,group,ok", [
    ("IC50", "IC50", True), ("CC50", None, True), ("LC50", "LC50", True), ("ic50", "", True),
    ("50% Cell death", "50% Cell death", True), ("50% Cytotoxicity", "50-60% Cytotoxicity", True),
    ("50% Killing", "50-60% Killing", True), ("48% Cytotoxicity", None, True), ("-", "50-60% Cytotoxicity", True),
    ("", "50-60% Killing", True), ("-", "IC50", True), ("", "50% Cell death", True),
    ("EC50", "EC50", False), ("LD50", "LD50", False), ("ED50", None, False), ("LC90", "LC90", False), ("IC90", "IC90", False),
    ("MEC", "MEC", False), ("LC", "LC", False), ("10% Cytotoxicity", "10-20% Cytotoxicity", False),
    ("90% Cytotoxicity", None, False), ("<=50% Cell death", None, False), ("<50% Cytotoxicity", None, False),
    ("50% Degranulation", "50-60% Degranulation", False), ("50% Hemolysis", None, False), ("-", "10-20% Killing", False),
    ("-", "20-30% Inhibition", False), (None, None, False)])
def test_which_cytotoxicity_rows_state_a_50_percent_effect(value, group, ok):
    assert is_50_percent_cytotoxicity(value, group) is ok


def test_cytotoxicity_uses_human_nucleated_cells_only_and_the_same_units_and_median():
    r = rec(SEQ,
            cact(10), cact(30, "CC50"), cact(500),
            cact(1, cell="Human erythrocytes"),                      # red cells belong to the hemolysis rule
            cact(2, cell="Mouse fibroblasts NIH 3T3"), cact(3, cell="Vero cells"), cact(4, cell="Chinese hamster ovary cells CHO-K1"),
            cact(5, cell="Normal breast cells MCF-10a"),            # human, written without the word
            cact(6, cell="CEM-SS cells"),
            cact(37.340928, unit="µg/ml"),                           # = 100 uM
            cact(7, "LD50"), cact(8, "10% Cytotoxicity"), cact(9, unit="mg/kg"))
    got = harvest_cytotoxicity([r])[SEQ]
    assert sorted(got) == pytest.approx(sorted([10, 30, 500, 5, 6, 100.0]))
    (s, y, w, n, med), = label_rows({SEQ: got})
    assert (y, n, w) == (1, 6, 4.0) and med == pytest.approx(20.0)           # median of 5, 6, 10, 30, 100, 500
    assert harvest_cytotoxicity([rec("AAXAA", cact(10))]) == {}              # non-standard residue: dropped
    assert harvest_hemolysis([r]) == {}                                      # an IC50 on red cells is not a stated 50% lysis


def test_a_cytotoxicity_row_is_not_a_hemolysis_row_and_vice_versa():
    both = rec(SEQ, act(10), cact(20))
    assert harvest_hemolysis([both]) == {SEQ: [10.0]}
    assert harvest_cytotoxicity([both]) == {SEQ: [20.0]}
