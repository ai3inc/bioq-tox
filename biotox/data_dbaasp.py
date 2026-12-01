"""Hemolysis training labels from a DBAASP download. The repository ships no DBAASP data: you download it from
https://dbaasp.org (free to use without restriction, with attribution: Pirtskhalava M. et al., Nucleic Acids Res. 49,
D288, 2021) and this module turns the peptide records into a training table.

Label rule (what the released `models/biotox-dbaasp-v1` was trained on):

  * records of HUMAN erythrocytes only (erythrocytes of other species, nucleated cells: not used here);
  * only measurements that state a 50% lysis (a stated 45-55% value, or the 50-60% group when no value is stated). A
    DBAASP "activity" is the concentration at which a STATED percent lysis was seen, not an HC50: a 10%-lysis point at
    40 uM says nothing about the HC50. Lysis values stated as an inequality (">50%", "<50%") are not 50% measurements and
    are dropped;
  * HC50 in micromolar. uM, nM, mM are converted; ug/ml is converted with the peptide's own mass:
        uM = (ug/ml) * 1000 / M      (1 ug/ml = 1 mg/l = (1/M) mmol/l = 1000/M umol/l, M in g/mol)
    A units string this module does not recognise (or none) drops the measurement; it is never guessed;
  * sequences of the 20 standard residues only, 5-120 residues (non-standard residues, D-amino acids written as other
    letters, X, B, Z, U, O... drop the whole peptide);
  * per sequence: the MEDIAN of its HC50 values, label 1 if that median is <= 100 uM, weight = min(n, 4) with n the number
    of values.

Mass is the free linear peptide (sum of average residue masses + water); C-terminal amidation and other modifications
change a real mass by about 1 Da, i.e. a ug/ml value by about 0.03% for a 30-residue peptide, and are ignored.

Cytotoxicity (`harvest_cytotoxicity`) follows the same rule on HUMAN NUCLEATED cells (a cell name containing "human", or
MCF-10A, HEK293, CEM-SS, CFBE41o-): only measurements that state a 50% effect (IC50, CC50, LC50, "50% cell death",
"50% cytotoxicity", "50% killing", or a stated 45-55% cytotoxicity / cell death / killing); EC50, LD50, ED50, LC90, IC90, MEC,
degranulation and inhibition percentages are not used; units, mass, median, 100 uM cut and weights as above.

    python -m biotox.cli prepare-dbaasp --dbaasp dbaasp.jsonl --train train.tsv --reference reference.txt
"""
from __future__ import annotations

import csv
import json
import re
from statistics import median
from typing import Iterable, Iterator

from .features import AAO, valid_sequence

_AA = frozenset(AAO)

# Average residue masses in a peptide chain (Da).
RESIDUE_MASS = {
    "A": 71.0788, "R": 156.1875, "N": 114.1038, "D": 115.0886, "C": 103.1388, "E": 129.1155, "Q": 128.1307,
    "G": 57.0519, "H": 137.1411, "I": 113.1594, "L": 113.1594, "K": 128.1741, "M": 131.1926, "F": 147.1766,
    "P": 97.1167, "S": 87.0782, "T": 101.1051, "W": 186.2132, "Y": 163.1760, "V": 99.1326}
WATER = 18.01528

HC50_POSITIVE_UM = 100.0     # label 1 when the median HC50 is at or below this
MIN_LEN, MAX_LEN = 5, 120    # the range the model is trained on
LYSIS_LO, LYSIS_HI = 45.0, 55.0   # a stated lysis in this window counts as "50% lysis"

_UM = {"um", "µm", "μm", "microm"}              # U+00B5 and U+03BC both occur in the wild
_UG_ML = {"ug/ml", "µg/ml", "μg/ml"}


def peptide_mass(seq: str) -> float:
    return sum(RESIDUE_MASS[c] for c in seq) + WATER


def _name(x) -> str:
    if isinstance(x, dict):
        return str(x.get("name") or x.get("description") or "")
    return str(x or "")


def to_uM(activity, unit, seq: str):
    """Concentration in micromolar, or None when the value or the unit cannot be used."""
    try:
        v = float(str(activity).replace("<", "").replace(">", "").strip())
    except (TypeError, ValueError):
        return None
    if not (0 < v <= 1e6):               # DBAASP stores "not active" as 1111111; zero and negatives are not measurements
        return None
    u = _name(unit).lower().strip()
    if u in _UM:
        return v
    if u == "nm":
        return v * 1e-3
    if u == "mm":
        return v * 1e3
    if u in _UG_ML:
        if not seq or set(seq) - _AA:
            return None
        return v * 1e3 / peptide_mass(seq)
    return None


def lysis_percent(value_text, group_text=None):
    """The percent lysis a DBAASP row states, or None. `value_text` is e.g. "50% Hemolysis"; when it has no number the
    group "50-60% Hemolysis" gives the midpoint. A value stated as an inequality (">50%") returns None."""
    t = (_name(value_text) or "").strip().lower()
    m = re.search(r"([<>≤≥]=?)?\s*(\d+(?:\.\d+)?)\s*%", t)
    if m:
        return None if m.group(1) else float(m.group(2))
    g = _name(group_text).lower()
    m = re.search(r"(\d+)\s*-\s*(\d+)\s*%\s*hemolysis", g)
    if m:
        return (float(m.group(1)) + float(m.group(2))) / 2.0
    return None


def _is_human_rbc(cell: str) -> bool:
    c = cell.lower().strip()
    if not any(r in c for r in ("erythrocyte", "red blood", "rbc")):
        return False
    return "human" in c or "homo" in c or c in ("rbc", "erythrocyte", "human erythrocytes")


def iter_records(path) -> Iterator[dict]:
    """Peptide records from a file you downloaded from DBAASP: JSON Lines (one record per line, bare or wrapped as
    {"rec": {...}}), a JSON list of records, or one JSON object with the records under "data"."""
    with open(path, encoding="utf-8") as f:
        first = f.readline()
        f.seek(0)
        lines_are_json = False
        if not first.lstrip().startswith("["):
            try:
                one = json.loads(first)
                lines_are_json = isinstance(one, dict) and not isinstance(one.get("data"), list)
            except json.JSONDecodeError:
                pass                                   # a pretty-printed object spans several lines
        if lines_are_json:
            for ln in f:
                if ln.strip():
                    try:
                        yield _unwrap(json.loads(ln))
                    except json.JSONDecodeError:
                        continue                       # a damaged line costs that one record, not the file
            return
        obj = json.load(f)
    items = obj if isinstance(obj, list) else obj["data"] if isinstance(obj, dict) and isinstance(obj.get("data"), list) else [obj]
    for it in items:
        yield _unwrap(it)


def _unwrap(it):
    if isinstance(it, dict) and isinstance(it.get("rec"), dict):
        return it["rec"]
    return it if isinstance(it, dict) else {}


def _activities(rec: dict):
    return rec.get("hemoliticCytotoxicActivities") or rec.get("hemolyticCytotoxicActivities") or []


def harvest_hemolysis(records: Iterable[dict], min_len: int = MIN_LEN, max_len: int = MAX_LEN) -> dict:
    """{sequence: [HC50 in uM, ...]} from 50%-lysis measurements on human erythrocytes (see the module docstring)."""
    out: dict = {}
    for rec in records:
        seq = str(rec.get("sequence") or "").upper().strip()
        if not seq or set(seq) - _AA or not (min_len <= len(seq) <= max_len):
            continue
        for act in _activities(rec):
            if not isinstance(act, dict) or not _is_human_rbc(_name(act.get("targetCell"))):
                continue
            pct = lysis_percent(act.get("activityMeasureForLysisValue"), act.get("activityMeasureForLysisGroup"))
            if pct is None or not (LYSIS_LO <= pct <= LYSIS_HI):
                continue
            v = to_uM(act.get("activity"), act.get("unit") or act.get("concentrationUnit"), seq)
            if v is not None:
                out.setdefault(seq, []).append(v)
    return out


_CYTO_NAMED = {"ic50", "cc50", "lc50"}
_CYTO_WORDS = re.compile(r"cytotoxicity|cell death|killing")
_HUMAN_NUCLEATED_EXTRA = ("mcf-10a", "hek293", "cem-ss", "cfbe41o")


def _is_human_nucleated(cell: str) -> bool:
    c = cell.lower().strip()
    if not c or "erythrocyte" in c or "red blood" in c or c == "rbc":
        return False
    return "human" in c or any(x in c for x in _HUMAN_NUCLEATED_EXTRA)


def is_50_percent_cytotoxicity(value_text, group_text=None) -> bool:
    """True when the row states a 50% cytotoxic effect: IC50 / CC50 / LC50 or a 50% (45-55) cytotoxicity, cell death or
    killing. Inequalities ("<=50% cell death") and every other measure (EC50, LD50, LC90, ...) are False."""
    v = (_name(value_text) or "").strip().lower()
    g = _name(group_text).strip().lower()
    if v in _CYTO_NAMED:
        return True
    m = re.search(r"([<>≤≥=]+)?\s*(\d+(?:\.\d+)?)\s*%\s*(.*)", v)
    if m:
        if m.group(1) or not _CYTO_WORDS.search(m.group(3)):
            return False
        return LYSIS_LO <= float(m.group(2)) <= LYSIS_HI
    if v in ("", "-"):                                   # only the group is stated
        if g in _CYTO_NAMED:
            return True
        m = re.search(r"(\d+)\s*-\s*(\d+)\s*%\s*(cytotoxicity|killing)", g)
        if m:
            return LYSIS_LO <= (float(m.group(1)) + float(m.group(2))) / 2.0 <= LYSIS_HI
        return g == "50% cell death"
    return False


def harvest_cytotoxicity(records: Iterable[dict], min_len: int = MIN_LEN, max_len: int = MAX_LEN) -> dict:
    """{sequence: [CC50-type value in uM, ...]} from 50%-effect measurements on human nucleated cells."""
    out: dict = {}
    for rec in records:
        seq = str(rec.get("sequence") or "").upper().strip()
        if not seq or set(seq) - _AA or not (min_len <= len(seq) <= max_len):
            continue
        for act in _activities(rec):
            if not isinstance(act, dict) or not _is_human_nucleated(_name(act.get("targetCell"))):
                continue
            if not is_50_percent_cytotoxicity(act.get("activityMeasureForLysisValue"), act.get("activityMeasureForLysisGroup")):
                continue
            v = to_uM(act.get("activity"), act.get("unit") or act.get("concentrationUnit"), seq)
            if v is not None:
                out.setdefault(seq, []).append(v)
    return out


def label_rows(hc50: dict, cutoff: float = HC50_POSITIVE_UM):
    """[(sequence, label, weight, n, median_hc50_uM)] sorted by sequence."""
    rows = []
    for s in sorted(hc50):
        vals = hc50[s]
        if not vals:
            continue
        med = float(median(vals))
        rows.append((s, int(med <= cutoff), float(min(len(vals), 4)), len(vals), med))
    return rows


def write_training_tsv(rows, path) -> None:
    """The training file `biotox train` reads: header seq, label, weight (n and median_hc50_uM are extra columns)."""
    with open(path, "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["seq", "label", "weight", "n", "median_hc50_uM"])
        for s, y, wt, n, med in rows:
            w.writerow([s, y, f"{wt:g}", n, f"{med:.6g}"])


def reference_sequences(records: Iterable[dict], exclude: Iterable[str], lo: int = 5, hi: int = 200) -> list:
    """A label-free reference population for the quantile grids: every distinct valid DBAASP sequence that is NOT a
    training row. (It carries no labels and is only used to place each arm's scores on a 0..1 scale.)"""
    ex = set(exclude)
    seen, out = set(), []
    for rec in records:
        s = str(rec.get("sequence") or "").upper().strip()
        if s and s not in ex and s not in seen and valid_sequence(s, lo, hi):
            seen.add(s)
            out.append(s)
    return sorted(out)
