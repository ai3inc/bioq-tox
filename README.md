# BioQ-Tox

Toxicity models that AI3 builds itself, under one name: **BioQ-** and what the model reads. The models are the ones behind the toxicity check in [BioQ](https://bioq.bio/toxicity-guide), where each sits next to the published models we vetted for the other questions. Code is Apache-2.0. Weights are published only where the data terms allow it, and this page says which.

| Model | Reads | Question | Code | Weights | Where it is measured |
|---|---|---|---|---|---|
| **BioQ-Hemo** | peptide, 5 to 200 residues | hemolysis of human red cells (plus an experimental cytotoxicity head) | Apache-2.0, [HEMO.md](HEMO.md) | the DBAASP-only model is here (`models/biotox-dbaasp-v1`); the larger model behind the BioQ service is **not** released, its training pool has data whose terms are unclear | [MODEL_CARD.md](MODEL_CARD.md): AUROC 0.79 (95% CI 0.72 to 0.87) on 408 held-out clusters, and what it does on peptides unlike its training data |
| **BioQ-Toxin** | protein, 36 to 1000 residues | does it look like a known natural toxin (UniProt keyword KW-0800)? | Apache-2.0, [TOXIN.md](TOXIN.md) | released, `weights/toxin-0.1` (Apache-2.0; UniProt CC BY 4.0) | [MODEL_CARD_TOXIN.md](MODEL_CARD_TOXIN.md): AUROC 0.961 on toxins new to UniProt, **0.946 for a model that only knows the organism's lineage**; 1,000 public designed proteins scored |
| **BioQ-Mito** | small molecule (SMILES) | does it disturb mitochondrial membrane potential in the Tox21 HepG2 screen? | Apache-2.0, [mito/](mito/) | **withheld** until NCATS confirms the data terms in writing ([mito/weights](mito/weights/README.md)) | [mito/MODEL_CARD.md](mito/MODEL_CARD.md): AUROC 0.93 (0.92 to 0.94) against 0.86 for a 12-descriptor model, 0.89 where the nearest training compound is less than 0.4 similar |

These are screening signals. A flag means "looks like", a clear call is not a safety statement, and the cards give the range each model was measured in. None of them has been shown to beat other published models; the cards report each against the strongest simple baseline we could build, and say where it does not win.

## Why a family

Models for peptide toxicity, protein toxins and in vitro mitochondrial effects are rare as servable, permissively licensed code with evidence on inputs unlike the training data. We built each one where we found no such model, measured it by how new each test sequence or compound is, and published the numbers next to the code. The BioQ- prefix marks the models AI3 trained; the rest of the toxicity check uses published models, each named with its licence on the page.

## Names, and the names that did not change

| Name | Earlier names | What stays as it was |
|---|---|---|
| BioQ-Hemo | BioTox | Python package `biotox`, command `biotox`, folder `models/biotox-dbaasp-v1` |
| BioQ-Toxin | `ptox-toxin`, BioTox-Toxin | module `biotox.toxin`, folder `weights/toxin-0.1`, the API id `ptox-toxin` |
| BioQ-Mito | `stox-own` | Python package `stox_own`, the API row id `mito_membrane_potential_tox21` |

Code and API identifiers keep their names so that nothing built on them breaks. Releases up to 0.3.1 carry the earlier names, and the old address `github.com/latemonk/biotox` redirects here.

## Run the tests

```bash
pip install -e ".[test]" && pytest -q          # BioQ-Hemo and BioQ-Toxin: no GPU, no download, no data
cd mito && pip install -e ".[test]" && pytest -q   # BioQ-Mito (needs RDKit; see mito/pyproject.toml)
```

## Licence and credits

Apache-2.0 for the code in this repository ([LICENSE](LICENSE), [NOTICE](NOTICE)). Data credits and terms: [DATA_PROVENANCE.md](DATA_PROVENANCE.md), [DATA_PROVENANCE_TOXIN.md](DATA_PROVENANCE_TOXIN.md), [mito/DATA_PROVENANCE.md](mito/DATA_PROVENANCE.md). Built by AI3 Inc., [ai3discovery.com](https://ai3discovery.com).
