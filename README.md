<p align="center">
  <img src="assets/banner.jpg" alt="BioQ-Tox - peptides, proteins, small molecules: open recipes, open numbers, stated limits" width="100%">
</p>

<p align="center">
  <a href="README.ko.md"><b>한국어</b></a> ·
  <a href="https://bioq.bio/toxicity-guide"><b>Try the models in BioQ</b></a> ·
  <a href="#the-three-models">Models</a> ·
  <a href="#measured-not-ranked">Measured, not ranked</a> ·
  <a href="benchmarks/README.md">Benchmark pages</a> ·
  <a href="DATA_PROVENANCE.md">Data and terms</a>
</p>

# BioQ-Tox

**Open toxicity models for peptides, proteins and small molecules, with the recipe, the data terms and the limits next to every number.**

Toxicity models you can put in a product are rare: most published predictors state no licence, ship no weights, or were scored on sets where
the answer leaks. BioQ-Tox is what AI3 Inc. built where we found nothing we could serve: one family, named by what the model reads,
measured against the strongest simple baseline we could construct, and published together with the places where it does not win.
The same models run behind the toxicity check in [BioQ](https://bioq.bio/toxicity-guide).

## Why BioQ-Tox

- **A recipe you can run.** Rebuild a model from the public data with the scripts in this repository, or load the released weights.
  Model files are plain `.npz` arrays and one JSON file: nothing is pickled and nothing runs code when it is loaded.
- **Numbers that say what they cannot say.** Every card reports the model next to length, composition, homology and lineage baselines,
  by how new each test sequence or compound is. For BioQ-Toxin a model that only knows the organism's lineage reaches AUROC 0.946
  against 0.961 for the model: the card says so on its first page.
- **No ranking claims.** None of the three models has been shown to beat another published model. We ran the comparisons we could make
  fairly and [published them](#measured-not-ranked), including the ones where a leak made the comparison unfair to us or in our favour.
- **Data terms written down.** [DATA_PROVENANCE.md](DATA_PROVENANCE.md) quotes the terms of every source. Where a source's terms are
  unclear, this page says so and what we decided: the BioQ-Hemo service model's weights stay private, the BioQ-Mito weights are released with attribution and without a written confirmation, and `DATA_PROVENANCE.md` has the details.
- **Small and local.** Scoring needs a CPU and the pinned ESM-2 650M embedding for the sequence models, RDKit for the molecule model. Apache-2.0.

## The three models

| Model | Reads | Question | Code | Weights | Where it is measured |
|---|---|---|---|---|---|
| **BioQ-Hemo** | peptide, 5 to 200 residues | hemolysis of human red cells (plus an experimental cytotoxicity head) | Apache-2.0, [HEMO.md](HEMO.md) | the DBAASP-only model is here (`models/biotox-dbaasp-v1`); the larger model behind the BioQ service is **not** released, its training pool has data whose terms are unclear | [MODEL_CARD.md](MODEL_CARD.md): AUROC 0.79 (95% CI 0.72 to 0.87) on 408 held-out clusters, and what it does on peptides unlike its training data |
| **BioQ-Toxin** | protein, 36 to 1000 residues | does it look like a known natural toxin (UniProt keyword KW-0800)? | Apache-2.0, [TOXIN.md](TOXIN.md) | released, `weights/toxin-0.1` (Apache-2.0; UniProt CC BY 4.0) | [MODEL_CARD_TOXIN.md](MODEL_CARD_TOXIN.md): AUROC 0.961 on toxins new to UniProt, **0.946 for a model that only knows the organism's lineage**; 1,000 public designed proteins scored |
| **BioQ-Mito** | small molecule (SMILES) | does it disturb mitochondrial membrane potential in the Tox21 HepG2 screen? | Apache-2.0, [mito/](mito/) | released, `mito/weights/mito_membrane_potential` (Apache-2.0; Tox21 attribution, no written confirmation from NCATS, see [the terms](mito/weights/README.md)); the recipe also rebuilds it from public PubChem data | [mito/MODEL_CARD.md](mito/MODEL_CARD.md): AUROC 0.93 (0.92 to 0.94) against 0.86 for a 12-descriptor model, 0.89 where the nearest training compound is less than 0.4 similar |

These are screening signals. A flag means "looks like", a clear call is not a safety statement, and the cards give the range each model
was measured in.

**When to use which.** BioQ-Hemo for ordering short candidate peptides by hemolysis risk (the released model's training peptides have a median length of 18
residues). BioQ-Toxin for proteins of 36 residues and up, with the clearest edge from 51; for peptides up to 35 residues use ToxinPred 3.0
(we compared them, below).
BioQ-Mito as one more signal for a small molecule next to the published models in BioQ, not instead of them.

## Measured, not ranked

Comparisons made on 2026-12-02 with a protocol written before any score, leak control, and paired 95% intervals.
Aggregate numbers only; protocols and limits are in [`benchmarks/`](benchmarks/README.md).

| Comparison | What we found | Reading |
|---|---|---|
| **BioQ-Toxin vs ToxinPred 3.0**, same sequences ([card](MODEL_CARD_TOXIN.md)) | AUROC 0.937 vs 0.758 at 51-100 residues, 0.939 vs 0.800 at 101-200 (differences +0.18 and +0.14, intervals exclude 0). Up to 35 residues ToxinPred 3.0 is higher: 0.839 vs 0.702 | Better test result from 51 residues; hand short peptides to ToxinPred 3.0. No rank claim. |
| **BioQ-Mito vs ADMET-AI**, Tox21 SR-MMP ([page](benchmarks/mito-vs-admet-ai/README.md)) | On the standard TDC test set, with every test molecule removed from our training: 0.906 vs 0.952. ADMET-AI's training script covers the whole TDC set, test molecules included, so this is not a clean comparison; the same leak gives our own model 0.993. On the small leak-free set (280 molecules, below the 300 we had set as a floor, so descriptive only): 0.888 vs 0.870, difference +0.018 (-0.018 to +0.059) | Inconclusive. We do not claim to be better, and the standard split cannot show we are worse. |
| **BioQ-Hemo vs HemoPI 2.0**, peptides left after purging ([page](benchmarks/hemo-vs-hemopi2/README.md)) | The pre-registered clean test set had **0** peptides: every public hemolysis set overlaps one training set or another. On two reduced post-hoc sets of 84 and 82 peptides: the service model 0.741 vs 0.636 and the released DBAASP-only model 0.687 vs 0.597, both with intervals that include 0 | No clear difference. Public data cannot settle this; new erythrocyte measurements could. |
| **DBAASP-only recipe vs the pooled recipe** ([page](benchmarks/hemo-clean-pool/README.md)) | Grouped cross-validation on DBAASP labels: the DBAASP-only recipe is not worse than the pooled recipe (0.760 vs 0.721). On TIGER's labels of the same peptides: a tie (difference -0.001) | Training on the source with the clearest terms costs nothing we could measure. The label source changes the answer, so read both. |

## Quick start

```bash
git clone https://github.com/ai3inc/bioq-tox && cd bioq-tox
pip install -e ".[esm,test]"
```

```bash
# BioQ-Hemo: score a peptide with the released weights (downloads the pinned ESM-2 650M, about 2.6 GB, on first use)
biotox score --model models/biotox-dbaasp-v1 --seq GIGAVLKVLTTGLPALISWIKRKRQQ

# BioQ-Toxin: does a protein look like a known natural toxin? (needs MMseqs2 on PATH)
python -m biotox.toxin score --model weights/toxin-0.1 --seq MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV
```

```python
from biotox import BioToxModel
m = BioToxModel.load("models/biotox-dbaasp-v1")        # NumPy arrays only; ESM-2 loads when you first score
m.score(["GIGAVLKVLTTGLPALISWIKRKRQQ"])                 # score, flag, per-arm scores, cytotoxicity_score
```

A score is a **rank score** for ordering candidates, not a probability, and it is the same alone or in a batch of a thousand. A flag marks
the clearly risky end of a fixed reference population; no flag does not mean safe.

**Rebuild BioQ-Mito** (or load the released weights in [`mito/weights`](mito/weights/README.md)). The label comes from one public PubChem deposition, the Tox21 HepG2
membrane-potential screen (AID 720637). [`mito/scripts/`](mito/scripts) holds the fetch, table, training and evaluation steps in order, and
[mito/README.md](mito/README.md#rebuild) lists them; the runs are deterministic, and a second full run reproduced every held-out number of the first.

## Use it in the product

The three models above are one part of a toxicity check that runs on peptides, proteins, antibodies and small molecules, next to the
published models we vetted for the other questions (CYP, hERG, skin, immunogenicity, and more), with the source, licence, evidence grade
and applicable range of every row on the page.

- **[BioQ toxicity check](https://bioq.bio/toxicity-guide)** - paste a SMILES, a peptide or protein sequence, or an antibody's VH and VL.
  Pages in eight languages; every row says what it was trained on and where it stops being reliable.
- **[BioQ API](https://bioq.bio/docs)** - `POST /api/v1/tox/predict` returns the same rows as JSON for a molecule, a peptide, a protein or an
  antibody; sign in for a key. The measured side is there too: what laboratories and agencies actually recorded for a compound
  (ToxCast, Tox21, DILIrank, hERG Central, and others), kept apart from the predictions on purpose.
- **[AI3 Discovery](https://ai3discovery.com/research)** - the research lab's reviews read the same flags for the compounds and designed
  proteins a study names, and the findings are written up on the site.
- **More open work from AI3 Inc.** - [pepbench-nc-hemolytic](https://github.com/ai3inc/pepbench-nc-hemolytic) (25 open models that score 99.26 ROC-AUC on PepBenchmark's hemolysis task with the paper's recipe reproduced; a benchmark model, not the one BioQ serves),
  [opentoolsearch](https://github.com/ai3inc/opentoolsearch) (open tool search for agents) and
  [toxgate-tdc](https://github.com/ai3inc/toxgate-tdc) (our small-molecule ADMET runs on the TDC benchmark, with what we did not win).

## Names, and the names that did not change

| Name | Earlier names | What stays as it was |
|---|---|---|
| BioQ-Hemo | BioTox | Python package `biotox`, command `biotox`, folder `models/biotox-dbaasp-v1` |
| BioQ-Toxin | `ptox-toxin`, BioTox-Toxin | module `biotox.toxin`, folder `weights/toxin-0.1`, the API id `ptox-toxin` |
| BioQ-Mito | `stox-own` | Python package `stox_own`, the API row id `mito_membrane_potential_tox21` |

Code and API identifiers keep their names so that nothing built on them breaks. Releases up to 0.3.1 carry the earlier names, and the old
address `github.com/latemonk/biotox` redirects here.

## Limits, in one place

- No model here has independent-laboratory evidence beyond the public data it was built from. Public hemolysis sets are largely re-reads of one database, and
  two sources that label the same peptide agree only 82-89% of the time, which caps what any hemolysis model can show.
- Mitochondrial membrane potential in a cell assay is not harm to people; a hit is often cytotoxicity or assay interference.
- Designed proteins are outside what BioQ-Toxin was fitted on: on 1,000 public designed proteins it flags 0.8% and is unsure on 10.9%
  ([card](MODEL_CARD_TOXIN.md)).
- A clear call is never a safety statement.

## Run the tests

```bash
pip install -e ".[test]" && pytest -q          # BioQ-Hemo and BioQ-Toxin: no GPU, no download, no data
cd mito && pip install -e ".[test]" && pytest -q   # BioQ-Mito (needs RDKit; see mito/pyproject.toml)
```

## Licence and credits

Apache-2.0 for the code in this repository ([LICENSE](LICENSE), [NOTICE](NOTICE)). Data credits and terms:
[DATA_PROVENANCE.md](DATA_PROVENANCE.md), [DATA_PROVENANCE_TOXIN.md](DATA_PROVENANCE_TOXIN.md), [mito/DATA_PROVENANCE.md](mito/DATA_PROVENANCE.md).
Built by AI3 Inc., [ai3discovery.com](https://ai3discovery.com).
