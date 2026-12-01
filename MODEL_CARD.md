# BioTox model card

**Model.** Two arms on a peptide sequence: (1) logistic regression on 26 composition features, (2) five random forests (500 trees each, `min_samples_leaf=3`, class-balanced) on ESM-2 650M layer-33 mean embeddings; blended 0.2 / 0.8 after each arm's score is mapped through a 999-knot quantile grid of a fixed reference population. Output: a rank score in 0..1 and a flag at the top 19.63% of that reference.

**Task.** Peptide hemolysis, as "median HC50 ≤ 100 µM" among peptides that have an HC50. Peptides of 5-200 standard residues are accepted, but the model is only checked on short ones: 98% of the service model's 4,411 training sequences are 50 residues or shorter (median 17, longest 115), so scores above about 50 residues are hints, not results. Not proteins, antibodies, nucleic acids, or peptides with non-standard residues. (The BioQ service also has a human-cell cytotoxicity head on the same embeddings, a logistic regression; it is not part of this first release.)

**What is released.** Code, recipe and evaluation tool (Apache-2.0). **Not** the service's trained weights: see [DATA_PROVENANCE.md](DATA_PROVENANCE.md).

## Measured, and what each number means

All of these are measurements of the **service's** model (the one trained on the pooled data), made before this package was cut from it.

| What was measured | Result | How to read it |
|---|---|---|
| Deployment cell (E9, 1,926 peptides) | AUROC 0.90 | **Not held-out**: 82% of its sequences were in the training pool. |
| The 349 E9 sequences outside the training pool | AUROC 0.866 | Same data source, new sequences. |
| QMAP HC50 consensus, 1,374 peptides, rank correlation \|ρ\| with log10 HC50, by identity to the training pool | ≥ 0.99: **0.72** · 0.60-0.99: **0.56** · < 0.60: **0.33** | The honest picture: the model is a good ranker of peptides like the ones it was trained on and a weak one of peptides unlike them. |
| Flag rate on QMAP (1,374 peptides, 55.4% hemolytic, a different base rate from the training pool) | 19.65% overall against a 19.63% target; **7.6%** among peptides under 60% identity | The cut holds on the whole set, but on new sequences the model flags far fewer peptides than on familiar ones: no flag on a new sequence says little. |

**Not this model.** The PepBenchmark nc-hemolytic ROC-AUC of 99.26 that we have reported elsewhere belongs to a fine-tuned ESM variant that scores near chance on other sources; the model BioQ serves, and this repository describes, is a different one. Do not quote 99.26 for it.

**Fidelity of this package.** On 28 peptides (24 drawn at random from a pooled set, plus melittin, magainin 2 and two short test sequences) this package's embedding, forest, composition head, quantile grids and blend, loaded from the service's own arrays, reproduced the live service's score to within 5e-5; the service rounds to four decimals and, after the same rounding, the 28 scores were identical. The check ran in a throw-away container with the pinned ESM-2 revision. It needs the service's weights, so it is not part of the public test suite; the public tests check each piece on synthetic data instead.

## Intended use and limits

* Ranking candidate peptides to decide what to synthesise and test first. Read the novelty band: a score for a sequence that is under 60% identical to anything in the training data is a hint, not a result.
* Not a substitute for a hemolysis assay. No clinical, regulatory or safety claim is made.
* The training labels mix assays and thresholds from several sources; replicate measurements are averaged and weighted (min(n, 4)). One conversion fault in a DBAASP-derived label set (µg/ml scaled 1000×) was found and measured performance-neutral; a rebuild should use the corrected converter.
* No independent evaluation on a laboratory outside the training sources exists for this model; every public hemolysis dataset we know of overlaps the sources it was trained on.
