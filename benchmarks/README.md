# Benchmarks, 2026-12-02

Three measurement runs on our own models, written up with the contamination checks and the limits. Each folder has a `README.md` (what was measured, result tables with paired 95% intervals, the contamination verdict, limits, what would settle it) and a `PROTOCOL.md` (the protocol frozen before any model was scored, with its amendment log).

| folder | question | headline |
|---|---|---|
| [mito-vs-admet-ai](mito-vs-admet-ai/README.md) | BioQ-Mito against ADMET-AI on Tox21 SR-MMP | Behind ADMET-AI on the standard TDC split (AUROC 0.906 against 0.952), but ADMET-AI was trained on those molecules. The leak control shows what a leak is worth: +0.087 AUROC. On the only leak-free set we could build (280 molecules, below the protocol's size floor) the result is inconclusive (+0.018, 95% CI -0.018 to +0.059). |
| [hemo-vs-hemopi2](hemo-vs-hemopi2/README.md) | BioQ-Hemo against HemoPI 2.0 on peptides left after purging | No clear difference. The clean primary test set had 0 peptides; the two reduced sets (84 and 82 peptides) were defined after the purge counts were seen. HLPpred 2.0 could not be run (memory). |
| [hemo-clean-pool](hemo-clean-pool/README.md) | BioQ-Hemo trained on DBAASP only, against the pooled recipe | No loss measured on DBAASP labels, a tie on TIGER labels (exploratory). The label source matters. |

## How to read them

* **Protocols were frozen first.** Each protocol was written and logged before any model score existed. Changes are dated amendments, and each says whether any score existed when it was made. Amendments are shown as they were.
* **Verdict words.** *Clear difference* and *ahead* have a fixed meaning in each protocol (an interval that excludes 0, plus a minimum size or a same-sign second metric). *No clear difference* and *inconclusive* mean the interval includes 0, not that the models are equal. *CLEAN*, *CONTAMINATED* and *UNKNOWN* describe whether a model's training data overlap the test molecules or peptides; unknown is treated as contaminated.
* **Intervals.** All 95% intervals are bootstrap percentile intervals, and differences are paired (same resamples for every arm). There is no multiplicity adjustment.
* **Aggregate numbers only.** No molecule or peptide sequences, per-item scores, test-set files or third-party data files are published here. The Tox21-derived tables have provisional redistribution terms. Competitor models were used as published (HemoPI 2.0 as an unmodified package in a separate process), and no competitor code or weights are copied into this repository.
* **The service's pooled model** is not released, and its pool includes sources with unclear terms (see `DATA_PROVENANCE.md`). Where a run used it, the pool's size and per-source composition are not given.
* **None of these pages supports a rank or superiority claim** unless its own README says the data do. Each README ends its short answer with that sentence.
