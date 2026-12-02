# BioQ-Mito

_Called `stox-own` in the BioQ service and in the first draft of this folder; the Python package keeps the name `stox_own`._

BioQ-Mito is the first model of a small-molecule toxicity effort: models that we trained ourselves on public data, for questions where no servable public model exists, and a way to measure them honestly. Apache-2.0 (code).

> **Status, read first.** Version 0.2.0. We tried 19 endpoint tables (carcinogenicity, developmental, reproductive, kidney, nervous-system, blood and thyroid findings from animal studies; mitochondrial, thyroid-axis, cytotoxicity, DNA-damage and stress assays from the Tox21 screen). Ten had enough data to model; **one passed the decision rule: mitochondrial membrane potential disruption (Tox21 HepG2)**, held-out AUROC 0.93 (95% CI 0.92-0.94) against 0.86 for a 12-descriptor model, 0.89 where the nearest training compound is less than 0.4 Tanimoto similar. The other nine did not beat the strongest trivial baseline by the required margin (or by anything). **The weights are released** in [`weights/mito_membrane_potential`](weights/README.md) (0.2.0, 2026-12-02), with Tox21 attribution, on the basis described in [DATA_PROVENANCE.md](DATA_PROVENANCE.md): no licence text exists, NCBI places no restrictions on the PubChem data, and NCATS has not been asked to confirm in writing. The code and the recipe are here too. Details: [MODEL_CARD.md](MODEL_CARD.md), [RESULTS.md](RESULTS.md), [PROTOCOL.md](PROTOCOL.md).

## Why it exists

Developmental and reproductive toxicity, organ findings, thyroid effects and in vitro mitochondrial toxicity have almost no open, servable models: the regulatory-grade tools carry no licence or a restrictive one, and the open ones are web portals. Public animal-study and screening data exist (EPA ToxRefDB, NLM CPDB, the Tox21 depositions). We asked whether a model trained on them is any good **on compounds unlike its training set**, and whether it beats simple baselines. For nine of ten endpoints the answer is no, and this repository says so with numbers instead of shipping them.

## What is in it

```
stox_own/chem.py       standardisation, Morgan counts, RDKit descriptors, Tanimoto
stox_own/predict.py    inference from NumPy arrays and LightGBM text files (no pickle)
stox_own/evalkit.py    Butina clusters, grouped folds, similarity bands, baselines, cluster bootstrap, calibration
stox_own/alerts.py     structural-alert baselines
scripts/build_tables.py   raw public files -> labelled tables (label rules are in the code and in DATA_PROVENANCE.md)
scripts/run_endpoint.py   evaluation, decision rule, final fit and export for one endpoint
scripts/run_all.sh        all endpoints, as run on 2026-12-02
scripts/make_results_md.py  results/*.json -> RESULTS.md
data/tables/           label tables of the licence-clear sources (ToxRefDB, CPDB)
results/               per-endpoint JSON and the held-out scores (npz)
```

## Rebuild

```bash
pip install -e ".[train,test]"
# raw data: PubChem Tox21 AIDs (scripts/fetch_pubchem_assays.py), ToxRefDB v1 endpoint matrix and CPDB files (see DATA_PROVENANCE.md), CAS -> structure (scripts/resolve_cas.py)
python scripts/build_tables.py RAW_DIR tables/
bash scripts/run_all.sh tables/ results/ weights/
python scripts/make_results_md.py results > RESULTS.md
pytest tests/
```

Everything is deterministic: a second full run reproduced every held-out number of the first.

## Use of a served model

```python
from stox_own import chem, predict
b = predict.Bundle("weights/mito_membrane_potential")      # needs RDKit and LightGBM: pip install -e ".[serve]"
mol, canon, ik = chem.standardise("CC(=O)Oc1ccccc1C(=O)O")
C, B, D = chem.featurise([mol], b.names)
p = b.calibrate(b.raw(C, D))[0]                            # calibrated probability of a screening hit
sim = b.max_tanimoto(B[0])                                 # nearest training compound; read p together with it
```

A probability here is a screening signal for a cell assay, not a statement about harm to people. Read [MODEL_CARD.md](MODEL_CARD.md) section 4 before using it.
