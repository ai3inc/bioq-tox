# BioTox

Peptide **hemolysis** scoring from the amino-acid sequence alone: a composition head and an ESM-2 forest, blended on fixed quantile grids. Apache-2.0.

BioTox is the peptide model behind the toxicity check in [BioQ](https://bioq.bio/toxicity-guide), where it sits next to the best published model for each other question (small-molecule liver, heart and interaction calls, peptide toxin-likeness). This repository is the model's code: feature extraction, embedding, training, scoring and a way to measure it honestly.

> **Status, read first.** This release contains the **code, the training recipe and the evaluation tool**. It does **not** contain trained weights. The service's weights were fitted on a pool that includes datasets whose licences are unclear or conflicting (see [DATA_PROVENANCE.md](DATA_PROVENANCE.md)); written confirmation from the data providers is pending, and we will release weights when they confirm the terms. Until then you train on data you are entitled to use, with the same architecture and hyper-parameters.

## Why it exists

Of 45 published peptide and protein toxicity or hemolysis predictors and benchmarks we reviewed in December 2026 (our reading of their repositories, corrections welcome), 33 state no licence, 5 are GPL-3.0, and 5 prediction models carry a permissive licence on their code (two more permissively licensed entries are benchmark datasets). Among the models we could actually serve, we found none with independent evidence on sequences unlike its training data. For a company that wants to use such a model in a product, that is a thin shelf. So we built one we could vouch for the licence of, measured how it behaves on new sequences, and published both.

## What it does

```
sequence ──► composition features (26) ──► logistic head ──┐
         └─► ESM-2 650M, layer 33, mean over residues ──► 5 forests × 500 trees ─┤
                                                                   quantile grids ─► 0.2 · comp + 0.8 · esm  ─► score in 0..1, flag at the top ~20%
```

* Peptides are the intended input: 98% of the service model's training sequences are 50 residues or shorter (median 17, longest 115). Input is accepted from 5 to 200 residues, but anything over about 50 residues is outside what the model has seen: read its scores as hints.
* The score is a **rank score** for ordering candidates, not a probability. A flag marks the clearly risky end (the top 19.63% of a reference population by default); no flag does not mean safe.
* A score is a property of the sequence: it is the same alone or in a batch of a thousand, because each arm's raw score goes through a stored quantile grid of a fixed, label-free reference population.
* Model files are plain `.npz` arrays and one JSON file. Nothing is pickled, nothing runs code when it is loaded.
* The ESM-2 model is pinned to a revision; pooling excludes the start and end tokens, exactly as the heads were fitted (this matters: pooling over the raw attention mask is a different vector).

## Use

```bash
pip install -e ".[esm,test]"

# 1. train on your own labelled peptides (TSV header: seq  label  [weight])
biotox train --data train.tsv --reference unlabelled_reference.txt --out models/mine

# 2. score
biotox score --model models/mine --seq GIGAVLKVLTTGLPALISWIKRKRQQ

# 3. look at how it does on NEW sequences, not on a pooled number
python -m eval.bands --train train.tsv --test scored_test.tsv --column log10_hc50
```

`--reference` is a list of sequences that are **not** in the training file; their scores define the quantile grids and the flag threshold. The command refuses a reference that contains training rows.

## Measure it by novelty

`eval/bands.py` groups test peptides by their identity to the nearest training peptide (new < 0.60, related, in training ≥ 0.99) and reports a rank statistic per group. A pooled number hides the group that matters: on the service's model the rank correlation with measured HC50 falls from 0.72 (in training) to 0.56 (related) to **0.33** (new). See [MODEL_CARD.md](MODEL_CARD.md).

## Tests

```bash
pytest -q        # no GPU, no model download, no data: 18 tests
```

They pin the feature definition, the start/end-token exclusion in pooling, that the flat forest equals the scikit-learn forests' average, that a score does not depend on the batch, that saved arrays hold no pickles, and a full train → save → load → score round trip with a stand-in embedder.

## Licence

Apache-2.0 for this code (see [LICENSE](LICENSE) and [NOTICE](NOTICE)). ESM-2 is MIT-licensed and downloaded from Hugging Face at run time. Research use: these are predictions to help choose what to test first, not a substitute for an assay.


## Protein toxin-likeness (`biotox.toxin`, new in 0.2.0)

A second model in the same package: **does a protein of 36 to 1000 residues look like a known natural toxin?** (UniProtKB/Swiss-Prot keyword KW-0800, CC BY 4.0.) A homology arm (MMseqs2 best hit to a known toxin) and a learned arm (ESM-2 650M embedding, logistic regression), trained, tested and documented by novelty band, with the trained arrays (`weights/toxin-0.1/`, plain `.npz`, 11 MB) and the reference toxin FASTA with UniProt accessions.

* Read first: [MODEL_CARD_TOXIN.md](MODEL_CARD_TOXIN.md) (results by identity band on a time test and a cluster test, next to taxonomy-only, composition, length and homology baselines; including the finding that a taxonomy-only baseline is as high as the learned arm on the time test), [DATA_PROVENANCE_TOXIN.md](DATA_PROVENANCE_TOXIN.md), and the protocol written before the first score: [docs/TOXIN_PREREGISTRATION.md](docs/TOXIN_PREREGISTRATION.md).
* It is a screening signal. `clear` is not "safe", `flag` is not "toxic". It has not been measured on designed proteins.
* Score a sequence (needs MMseqs2 on PATH, which is GPL-3.0 and not included, and `pip install -e ".[esm]"`):

```bash
python -m biotox.toxin score --model weights/toxin-0.1 --seq MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV
```

* Rebuild everything (data, clusters, folds, embeddings, validation, the once-only test, deployment fit): the commands are at the end of the model card.
