# BioQ-Hemo model card (called BioTox until 2026-12-02)

Two models are described here and they are **not the same model**:

* **`models/biotox-dbaasp-v1`** (released, Apache-2.0): trained on DBAASP only. Section 1.
* **The BioQ service's model** (pooled training data, weights not released): measured before this release; section 2.

## 1. biotox-dbaasp-v1 (the released weights)

**Model.** Two arms on a peptide sequence: (1) logistic regression on 26 composition features, (2) five random forests (500 trees each, `min_samples_leaf=3`, class-balanced) on ESM-2 650M layer-33 mean embeddings; blended 0.2 / 0.8 after each arm's score is mapped through a 999-knot quantile grid of a fixed reference population. Output: a rank score in 0..1 and a flag at the top 19.63% of that reference. An experimental second output, `cytotoxicity_score`, is described in 1.4. Files: `comp_head.npz`, `esm_forest.npz` (4.1 MB), `grids.npz`, `cyto_head.npz`, `config.json`, `SHA256SUMS`; plain arrays, no pickle.

**Training data (all of it DBAASP; nothing else was used for training, reference population or any choice).** DBAASP human-erythrocyte hemolysis, rows that state a 50% lysis, converted to micromolar (µg/ml with the peptide's own mass), per-sequence median of replicates, label 1 = median HC50 ≤ 100 µM, weight min(n, 4). 2,035 peptides, 694 hemolytic (34.1%), 1,125 clusters at 0.60 identity, 209 peptides with two or more measurements. Length: median 18, 99.8% ≤ 50 residues, longest 69. The exact rule is `biotox/data_dbaasp.py` (tested on synthetic records); details and hashes in [DATA_PROVENANCE.md](DATA_PROVENANCE.md). Reference population for the grids and the flag threshold (label-free): the 7,519 other valid DBAASP sequences, so the flag marks the top 19.63% of *that* population, which is less hemolytic than the labelled peptides (the flag fires on 28-34% of labelled test peptides and on 36% of QMAP).

**Task and range.** Peptide hemolysis, as "median HC50 ≤ 100 µM" among peptides that have an HC50. 5-200 standard residues are accepted but the model has only seen 5-69: read anything above about 50 residues as a hint. Not proteins, antibodies, nucleic acids, or peptides with non-standard residues.

### 1.1 Measured by novelty (hemolysis)

How it was measured (`scripts/build_dbaasp_v1.py`, `eval/`): training peptides clustered at 0.60 identity (`eval/bands.identity`, single linkage: no pair across two clusters reaches 0.60); 20% of the clusters (408 peptides) set aside before any fit and evaluated once with a model fitted on the other 80%; five-fold cluster-grouped CV on that 80%; five-fold random CV with every test peptide banded by its identity to its own fold's training rows. 95% intervals are cluster bootstrap (2,000 draws). The recipe was used as is: nothing was tuned on any of these.

**Untouched held-out clusters** (408 peptides, 135 hemolytic; all under 0.60 identity to the training rows):

| score | AUROC (95% CI) | AP (95% CI) |
|---|---|---|
| Blend (released score) | 0.792 (0.721-0.865) | 0.658 (0.555-0.764) |
| ESM-2 forest alone | 0.784 (0.714-0.855) | 0.654 (0.553-0.757) |
| Composition logistic alone | 0.741 (0.653-0.830) | 0.569 (0.457-0.698) |
| Length only | 0.445 (0.371-0.506) | 0.306 (0.217-0.421) |
| Best-hit identity to training positives | 0.647 (0.579-0.706) | 0.475 (0.363-0.595) |
| Nearest-neighbour label | 0.664 (0.587-0.749) | 0.450 (0.360-0.572) |

**Cluster-grouped 5-fold CV** (1,627 peptides, 559 hemolytic; every test peptide under 0.60 to its training rows): blend AUROC 0.777 (0.743-0.809), AP 0.650 (0.599-0.701); ESM forest 0.774; composition 0.682 (0.646-0.719); length only 0.472; best hit to positives 0.601; nearest-neighbour label 0.666. Per-fold blend AUROC: 0.790, 0.703, 0.861, 0.770, 0.740 (folds differ by more than the interval of the pooled number suggests).

**Random 5-fold CV, by identity to the fold's training rows:**

| band | n (hemolytic) | blend AUROC | blend AP | composition AUROC | best hit to positives AUROC | nearest-neighbour label AUROC |
|---|---|---|---|---|---|---|
| new (< 0.60) | 741 (246) | 0.792 (0.754-0.825) | 0.675 (0.614-0.732) | 0.690 | 0.617 | 0.678 |
| related (0.60-0.99) | 886 (313) | 0.861 (0.826-0.892) | 0.758 (0.681-0.825) | 0.729 | 0.759 | 0.827 |
| in training (≥ 0.99) | 0 | - | - | - | - | - |
| all | 1,627 (559) | 0.831 (0.805-0.855) | 0.720 (0.666-0.768) | 0.711 | 0.681 | 0.771 |

(There is no "in training" row because every training sequence is unique; a test peptide cannot be identical to a training row.)

**QMAP** (1,325 peptides with a consensus HC50 and only standard residues; |ρ| of the blend with log10 HC50; each model banded by its own training set). QMAP is itself built from DBAASP, so many of its rows are in training for this model:

| band | released model (DBAASP only) | the service's pooled model |
|---|---|---|
| ≥ 0.99, in training | n 937: 0.723 (0.673-0.762) | n 1,019: 0.733 (0.699-0.762) |
| 0.60-0.99, related | n 53: 0.393 (0.167-0.613) | n 177: 0.584 (0.461-0.686) |
| < 0.60, new | n 335: 0.308 (0.179-0.420) | n 129: 0.331 (0.118-0.521) |

On the 129 peptides that are new to **both** training sets: released model 0.070 (0.004-0.310), pooled model 0.331 (0.118-0.521). As a hemolytic / not (HC50 ≤ 100 µM) ranking on the same 129: AUROC 0.438 (0.303-0.575) against 0.602 (0.467-0.734). Read this plainly: **on peptides unlike its training data this model shows no detectable signal on QMAP**, and the pooled model only a modest one; the DBAASP-only model is a ranker for peptides like the DBAASP ones.

**The "new" band is less new than it sounds.** The identity used for the bands is a contiguous-block lower bound. With a BLOSUM62 local alignment (identical positions over the shorter length), 88-95% of the "new" peptides have a training peptide at ≥ 0.60, but so do 75% of composition-preserving shuffles of the held-out peptides (median 0.625), so that measure cannot define "unrelated" for 10-30-residue peptides; the real median (0.80) is above the shuffled one, i.e. DBAASP peptides do have relatives. On the 150 grouped-CV peptides under 0.60 even by the lenient measure AUROC is 0.59 (0.44-0.71).

**Flag.** At the 19.63% cut of the DBAASP reference: on the held-out clusters it flags 28.4% of peptides with precision 66% and recall 56% (base rate 33%); on QMAP it flags 36.1% overall, 30.7% in the new band.

### 1.2 What it is not

A model trained on 2,035 peptides from one database. It has no independent evaluation on a laboratory outside DBAASP (every public hemolysis set we know of overlaps DBAASP or sources we did not use). Labels mix assays, species of donor, buffers and thresholds; replicate measurements are medians. Mass for the µg/ml conversion is the free linear peptide (C-terminal amidation changes a 30-mer's value by about 0.03%).

### 1.3 Fidelity and tests

`tests/test_release.py` loads the directory on a CPU with NumPy only and reproduces stored scores for ten fixed sequences (melittin, magainin 2, LL-37, indolicidin, buforin II, cecropin A, protegrin-1, two short helical peptides, poly-alanine) from stored ESM-2 vectors (made in a pod with the pinned ESM-2, fp32 on CPU); it also checks the SHA256SUMS, that nothing is pickled, and that a score does not depend on the batch. The canary scores were produced on Linux x86 and reproduced on macOS arm to 1e-7. GPU (fp16) embeddings were not compared with the CPU ones.

### 1.4 Cytotoxicity head (experimental)

Standardised ESM-2 vectors → logistic regression (C = 0.1, class-balanced), rank score in 0..1 through its own grid, **no flag** (no operating point was chosen). Trained on DBAASP human nucleated cells (names containing "human", MCF-10A, HEK293, CEM-SS, CFBE41o-), only rows that state a 50% effect (IC50, CC50, LC50, 50% cell death / cytotoxicity / killing), same units, median ≤ 100 µM, weight min(n, 4): 1,485 peptides, 719 positive, 924 clusters. This is a different label from the service's cytotoxicity head (which accepts any stated effect level) and the two are not comparable. Same protocol as 1.1:

| evaluation | n (positive) | ESM-2 logistic AUROC (95% CI) | AP | composition alone | length only | best hit to positives | nearest-neighbour label |
|---|---|---|---|---|---|---|---|
| held-out clusters (new) | 300 (144) | 0.713 (0.645-0.788) | 0.701 | 0.683 | 0.553 | 0.549 | 0.658 |
| cluster-grouped CV (new) | 1,185 (575) | 0.705 (0.658-0.746) | 0.675 | 0.671 | 0.473 | 0.578 | 0.586 |
| random CV, new < 0.60 | 618 (306) | 0.712 (0.671-0.753) | 0.723 | 0.660 | 0.467 | 0.567 | 0.607 |
| random CV, related 0.60-0.99 | 567 (269) | 0.848 (0.804-0.883) | 0.840 | 0.712 | 0.479 | 0.760 | 0.834 |

On new peptides it is above chance and above length or homology baselines, but its edge over composition alone is small (+0.03, intervals overlap on the held-out clusters). Treat it as a weak screening signal.

## 2. The BioQ service's model (pooled data, weights not released)

Measured before this release, on the model that was fitted on a pool that includes datasets whose licences are unclear or conflicting ([DATA_PROVENANCE.md](DATA_PROVENANCE.md)). Same architecture and hyper-parameters as section 1; 4,411 pooled groups.

| What was measured | Result | How to read it |
|---|---|---|
| Deployment cell (E9, 1,926 peptides) | AUROC 0.90 | **Not held-out**: 82% of its sequences were in the training pool. |
| The 349 E9 sequences outside the training pool | AUROC 0.866 | Same data source, new sequences. |
| QMAP HC50 consensus, 1,374 peptides, \|ρ\| with log10 HC50, by identity to the training pool | ≥ 0.99: **0.72** · 0.60-0.99: **0.56** · < 0.60: **0.33** | The model is a good ranker of peptides like the ones it was trained on and a weak one of peptides unlike them. (Reproduced exactly in the comparison of section 1.1.) |
| Flag rate on QMAP (1,374 peptides, 55.4% hemolytic) | 19.65% overall against a 19.63% target; **7.6%** among peptides under 60% identity | On new sequences the model flags far fewer peptides than on familiar ones: no flag on a new sequence says little. |

**Not this model.** The PepBench nc-hemolytic ROC-AUC of 99.26 that we have reported elsewhere belongs to a fine-tuned ESM variant that scores near chance on other sources; neither the service model nor the released one is that model. Do not quote 99.26 for either. That model is now published as its own repository, [ai3inc/pepbench-nc-hemolytic](https://github.com/ai3inc/pepbench-nc-hemolytic), with its weights, recipe and a verification script.

**Fidelity of this package to the service.** On 28 peptides this package's embedding, forest, composition head, quantile grids and blend, loaded from the service's own arrays, reproduced the live service's score to within 5e-5 (identical after the service's four-decimal rounding). That check needs the service's weights and is not part of the public tests.

## 3. Measured against other models and recipes (2026-12-02)

Written protocols before any score, paired 95% intervals, aggregate numbers only; pages in [`benchmarks/`](benchmarks/README.md).

* **Against HemoPI 2.0** (the service model on 84 peptides, the released model on 82, both left after a 90%-identity purge against every arm's training data): AUROC 0.741 against 0.636 and 0.687 against 0.597, differences +0.105 (-0.048 to +0.255) and +0.090 (-0.035 to +0.222): no clear difference. The pre-registered clean test set had 0 peptides, because every public hemolysis set overlaps our pool or HemoPI 2's training data; the two reduced sets are post hoc. HLPpred 2.0 could not be run (memory).
* **The released recipe against the pooled recipe**, same grouped cross-validation, scored on DBAASP labels: 0.760 (released recipe) against 0.721 (pooled recipe); on TIGER's labels of the same 816 peptides: tie, difference -0.001 (-0.029 to +0.028). Each recipe does best on the labeller whose conventions it trained on, so neither label source is neutral.
* No rank or superiority statement follows from any of this.

## Intended use and limits (both models)

* Ranking candidate peptides to decide what to synthesise and test first. Read the novelty band: a score for a sequence that is under 60% identical to anything in the training data is a hint, not a result.
* Not a substitute for a hemolysis assay. No clinical, regulatory or safety claim is made.
* Training labels mix assays and thresholds; replicate measurements are medians and weighted (min(n, 4)).
* No evaluation on a laboratory outside the training sources exists for either model.
