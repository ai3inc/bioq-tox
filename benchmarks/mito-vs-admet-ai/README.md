# BioQ-Mito against ADMET-AI on Tox21 SR-MMP, with a leak control

Run date: 2026-12-02. Frozen protocol and amendments: [PROTOCOL.md](PROTOCOL.md).

## Short answer

On the standard TDC split of the Tox21 SR-MMP endpoint (mitochondrial membrane potential), BioQ-Mito retrained without any test molecule scores AUROC 0.906. ADMET-AI scores 0.952. We are behind there.

That gap cannot be read as a real lead for ADMET-AI. The released ADMET-AI checkpoints were trained, by the authors' own training script, on a table that contains every one of those test molecules (we could not read the split indices from the checkpoints; the evidence is listed below). A leak control shows how much a leak can add: the same BioQ-Mito recipe fitted on the full pool, which contains 96.9% of the test molecules with their labels, scores 0.993 on them, which is 0.087 AUROC above the clean fit. The 0.046 gap is smaller than that.

The only leak-free test set we could build has 280 molecules. That is below the size floor fixed in the protocol (300 molecules, 30 hits, 30 non-hits), so it is not reportable. Shown for description only, it gives no clear difference (BioQ-Mito minus ADMET-AI: +0.018, 95% CI -0.018 to +0.059).

"Behind on a contaminated benchmark, no clear difference on a small clean one" is the whole supportable content. Neither is a ranking.

**No rank or superiority claim between BioQ-Mito and ADMET-AI is supported by these data.**

## What was measured

* **Endpoint and set (T1).** TDC `Tox21`, label `SR-MMP`, scaffold split (`seed=42`, fractions 0.7 / 0.1 / 0.2), the test part. 1,162 rows, 1,124 unique molecules after de-duplication by the first block of the InChIKey. The common set C1 is the 1,115 molecules that BioQ-Mito can score (9 cannot: 6 contain an element it does not cover, 3 are too large) and for which ADMET-AI returns a value. C1 has 246 hits (base rate 22.1%). Every headline number is on C1.
* **Metrics.** AUROC (primary) and AUPRC (secondary). Paired bootstrap: 2,000 resamples of the test molecules, the same indices for every arm, seed 20261202, percentile 95% intervals. Sensitivity run: the same bootstrap resampling Murcko scaffold groups (620 groups).
* **Arms.**
  * A: BioQ-Mito retrained with the purge below. The recipe is unchanged (the `mito/` folder of this repository); its inner cross-validation chose LightGBM, as for the served model.
  * B: ADMET-AI 2.0.1 from PyPI (Chemprop 2.3.1), default settings, column `SR-MMP`, original TDC SMILES as input.
  * C: physchem-12 (LightGBM on 12 descriptors). D: nearest-neighbour contrast. E: rank mean of C and D. All three are trained on A's purged pool.
  * F: the `sr-mmp` head of the NovoMCP release.
  * X: leak control, BioQ-Mito trained on the full pool. Never a result and never part of a comparison.
* **Purge.** Every T1 molecule (all 1,162 rows) was removed from BioQ-Mito's pool by InChIKey first block, then every pool compound with Tanimoto 0.9 or more (Morgan radius 2, 2,048 bits) to any test molecule. All or nothing; the script asserts zero overlap.
* **What a result means (fixed in advance).** A clear difference needs the AUROC difference interval to exclude 0, the size of the difference to be at least 0.02, and an AUPRC difference of the same sign whose interval also excludes 0. Because T1 is contaminated in ADMET-AI's favour, a lead for ADMET-AI on T1 supports no statement. A rank statement for BioQ-Mito needs a clear lead on T1 and on a reportable leak-free set.

## Overlap before and after the purge

| quantity | before | after |
|---|---|---|
| BioQ-Mito pool (compounds / hits) | 5,828 / 884 | 4,717 / 646 |
| T1 unique molecules present in the pool | 1,089 of 1,124 (96.9%) | 0 |
| near-duplicates (Tanimoto 0.9 or more, not identical) left after identical-structure removal | 22 (removed as well) | 0 |
| test rows (of 1,162) with a pool neighbour at 0.9 or more | 1,074 | 0 (largest remaining similarity 0.897) |
| test rows with a pool neighbour at 0.8 or more | 1,082 | 22 (not removed) |
| test rows with a pool neighbour at 0.7 or more | 1,102 | 71 (not removed) |
| median over test rows of the maximum Tanimoto to the pool | 1.000 | 0.435 |

In total 1,111 compounds (238 hits) were removed. The pool rebuild reproduced the model card exactly (5,828 compounds, 884 hits). The pool labels and the TDC labels agree on 99.94% of the 5,370 compounds they share (3 disagreements), so they are in practice the same measurement. That is why the purge matters, and also why the unpurged model has effectively seen the test labels.

## Results on T1 (1,115 molecules, 246 hits)

| arm | AUROC [95% CI] | AUPRC [95% CI] |
|---|---|---|
| A  BioQ-Mito, retrained with purge | 0.906 [0.886 to 0.925] | 0.740 [0.686 to 0.792] |
| B  ADMET-AI 2.0.1 | 0.952 [0.939 to 0.964] | 0.856 [0.816 to 0.895] |
| C  physchem-12 (LightGBM) | 0.827 [0.798 to 0.854] | 0.587 [0.524 to 0.649] |
| D  nearest-neighbour contrast | 0.765 [0.731 to 0.798] | 0.529 [0.465 to 0.598] |
| E  physchem + nearest neighbour (rank mean) | 0.858 [0.833 to 0.881] | 0.620 [0.556 to 0.686] |
| F  NovoMCP `sr-mmp` head | 0.509 [0.468 to 0.551] | 0.227 [0.198 to 0.268] |

Paired differences (molecule bootstrap):

| difference | AUROC diff [95% CI] | AUPRC diff [95% CI] | protocol reading |
|---|---|---|---|
| A minus B | -0.046 [-0.063 to -0.030] | -0.116 [-0.157 to -0.079] | clear difference, ADMET-AI ahead; **contaminated, supports no statement** |
| A minus C | +0.079 [+0.056 to +0.104] | +0.154 [+0.105 to +0.203] | clear difference, A ahead |
| A minus D | +0.141 [+0.107 to +0.176] | +0.212 [+0.146 to +0.271] | clear difference, A ahead |
| A minus E | +0.049 [+0.029 to +0.069] | +0.120 [+0.073 to +0.168] | clear difference, A ahead |
| B minus C | +0.125 [+0.099 to +0.153] | +0.270 [+0.215 to +0.327] | clear difference, B ahead |
| B minus E | +0.095 [+0.073 to +0.116] | +0.236 [+0.183 to +0.292] | clear difference, B ahead |
| A minus F | +0.397 [+0.351 to +0.440] | +0.514 [+0.454 to +0.563] | clear difference, A ahead |
| B minus F | +0.443 [+0.400 to +0.485] | +0.630 [+0.580 to +0.670] | clear difference, B ahead |

Every row that involves ADMET-AI (B) is on a set whose test molecules B was trained on, so those rows are not evidence of a real lead.

Scaffold-group bootstrap (sensitivity): A minus B -0.046 [-0.068 to -0.028], same reading; A minus C +0.079 [+0.049 to +0.113]; A minus E +0.049 [+0.027 to +0.071].

Other numbers on T1:

* ADMET-AI on all 1,124 T1 molecules (including the 9 BioQ-Mito cannot score): AUROC 0.953, AUPRC 0.859. Given the standardised SMILES instead of the original ones: AUROC 0.949. Individual scores moved by up to 0.36, so ADMET-AI's output is sensitive to the input form.
* Training randomness of A (LightGBM seeds 1 and 2 instead of the recipe's 0): AUROC 0.907 and 0.910, against 0.906. The spread from the seed is about 0.004, far below the 0.046 gap.
* **Leak control X** (BioQ-Mito trained on the full pool, as served, scored on the same T1 molecules): AUROC 0.993, AUPRC 0.987. This sizes the inflation a leak causes. It is not a comparison.
* BioQ-Mito's own model-card figure (cluster cross-validation inside the Tox21 library) is 0.928. The TDC scaffold test set is harder for it (0.906). The median maximum Tanimoto from a test molecule to the purged training pool is 0.43.

What the data do support, under the protocol's own rule: against the trivial baselines on this set, BioQ-Mito (purged) is clearly ahead of physchem-12, of nearest neighbour and of their rank mean. NovoMCP's `sr-mmp` head is at chance level and is not a usable comparator.

## Contamination verdicts

| arm | on T1 (TDC scaffold test) | on L (leak-free set, descriptive) |
|---|---|---|
| A BioQ-Mito, purged | **CLEAN**: 0 identical, 0 at 0.9 or more (table above). 22 molecules keep a neighbour at 0.8 to 0.9. | **CLEAN** by construction (L and its 0.9 neighbours removed from training, asserted) |
| B ADMET-AI | **CONTAMINATED**: trained on all 5,804 valid TDC SR-MMP molecules, T1 included | **CLEAN with respect to TDC Tox21**: no L molecule is in any of the 12 TDC Tox21 tables or within 0.9 of one. NOT checked against the other TDC tables ADMET-AI trains on (for example ClinTox, AMES, DILI). |
| C, D, E baselines | CLEAN (same purged pool as A) | CLEAN |
| F NovoMCP | **UNKNOWN**, treated as contaminated: its model card says only "Tox21 ... nuclear-receptor + stress-response heads"; no split is described | UNKNOWN |
| X leak control | CONTAMINATED by design | not applicable |

### Were ADMET-AI's checkpoints trained on the test molecules?

Yes, as far as it can be established without the authors' split files.

* Its training script runs Chemprop 2 on the merged table of all TDC classification datasets with five replicates. Chemprop 2's defaults are a random split of 0.8 / 0.1 / 0.1 with a different split seed per replicate (read from the installed Chemprop 2.3.1 source). There is no TDC scaffold hold-out. An average T1 molecule is in the training part of about 4 of the 5 models, and in the validation part of another half model. It is held out of all five only with probability 1e-5.
* The package's own table lists SR-MMP with size 5,804, equal to the 5,804 valid molecules of the TDC dataset (4,062 train + 580 valid + 1,162 test), the test part included.
* The ADMET-AI paper (Swanson et al. 2024, Bioinformatics) describes the same arrangement for v1. The installed package is v2, retrained from scratch. We could not read the split indices from the released checkpoints. The statement rests on the authors' script, the Chemprop defaults and the dataset size.
* Empirical probe (evidence only, because the populations differ): ADMET-AI AUROC on the TDC train part 0.950, validation 0.966, test 0.954. The held-out scaffold test part scores like its training data, which is what a model that was trained on it does. On the 280 molecules it cannot have seen (L) its AUROC is 0.870 [0.802 to 0.927]. Over the same two sets the clean BioQ-Mito fit moves from 0.906 to 0.888 and physchem-12 from 0.827 to 0.828. L is a different, small population, so the drop of about 0.08 is suggestive, not a measured leak size.

## The leak-free set L (descriptive only)

L is built from BioQ-Mito's own provenance pool: compounds that are not in any of the 12 TDC Tox21 tables and have no Tanimoto 0.9 neighbour in them. The pool has 5,828 compounds; 5,537 are in the TDC Tox21 union; 291 are not; 11 more are near-duplicates. L is **280 molecules, 44 hits, 236 non-hits**. It misses the protocol's molecule floor of 300, so no comparison is drawn from it (amendment 1). The reason: TDC's Tox21 tables already contain 95.0% of everything with an SR-MMP label in our files, so the part ADMET-AI cannot have seen is small. Labels on L are the pool labels, not the TDC labels.

These numbers carry no weight in any rule (n = 280, 44 hits, base rate 15.7%):

| arm | AUROC [95% CI] | AUPRC [95% CI] |
|---|---|---|
| A  BioQ-Mito, retrained with purge | 0.888 [0.839 to 0.931] | 0.655 [0.522 to 0.778] |
| B  ADMET-AI 2.0.1 | 0.870 [0.802 to 0.927] | 0.615 [0.472 to 0.757] |
| C  physchem-12 (LightGBM) | 0.828 [0.755 to 0.892] | 0.508 [0.371 to 0.650] |
| D  nearest-neighbour contrast | 0.816 [0.741 to 0.879] | 0.473 [0.338 to 0.634] |
| E  physchem + nearest neighbour (rank mean) | 0.883 [0.834 to 0.924] | 0.559 [0.423 to 0.710] |
| F  NovoMCP `sr-mmp` head | 0.540 [0.444 to 0.630] | 0.184 [0.126 to 0.288] |

| difference | AUROC diff [95% CI] | AUPRC diff [95% CI] | reading |
|---|---|---|---|
| A minus B | +0.018 [-0.018 to +0.059] | +0.040 [-0.058 to +0.136] | inconclusive |
| A minus C | +0.060 [+0.015 to +0.108] | +0.147 [+0.012 to +0.271] | clear difference, A ahead |
| A minus D | +0.072 [+0.007 to +0.143] | +0.182 [+0.037 to +0.291] | clear difference, A ahead |
| A minus E | +0.006 [-0.028 to +0.039] | +0.096 [-0.009 to +0.198] | inconclusive |
| B minus C | +0.042 [-0.006 to +0.090] | +0.107 [-0.040 to +0.248] | inconclusive |
| B minus E | -0.013 [-0.059 to +0.029] | +0.055 [-0.073 to +0.173] | inconclusive |

With 44 hits this set cannot separate differences of a few hundredths in either direction. For BioQ-Mito on L, the training pool was the full pool minus L and its near-duplicates (5,548 compounds, 840 hits).

## NovoMCP

The `sr-mmp` head of the NovoMCP `addie-models` release (MIT licence, attribution required) was run exactly as its service loader builds it, after a safe-load audit of the weights file. Its AUROC is 0.509 [0.468 to 0.551] on T1, 0.425 on the TDC train part and 0.540 on L: chance level, matching the `best_auc: 0.5` in its own metadata. Either the released head is degenerate or our reconstruction of its preprocessing differs from the service's. It is reported for completeness and has no bearing on the ranking question. Its training data are not documented well enough to call it clean.

## Limits

* One endpoint, one split, one comparison partner that cannot be made clean. T1 is the TDC scaffold split with seed 42; other seeds would give other test sets and other numbers. ADMET-AI's contamination can be bounded, not removed.
* L is too small: intervals of about plus or minus 0.05 AUROC.
* A is a single fit (seed 0, the recipe). The seed spread is small (about 0.004). The recipe was fixed before this benchmark and not tuned to it; the choice of model family by inner cross-validation is part of the recipe.
* ADMET-AI is the v2 package (2.0.1, Chemprop 2.3.1). The paper's numbers are for v1. It was run on the original SMILES as primary; its output depends visibly on input preprocessing.
* The purge removes identical structures and neighbours at 0.9 or more, not all similar chemistry. 22 test molecules keep a training neighbour at 0.8 to 0.9, and 71 at 0.7 or more (those 22 included). These are shown, not removed.
* The labels are a Tox21 cell-assay readout, and a hit includes cytotoxic and interfering compounds. Nothing here is about people.
* The 6 TDC SMILES that RDKit cannot parse (aluminium hydrides) were omitted by TDC itself. PyTDC 0.3.6 crashes on them in the scaffold split (an undefined `print_sys`), so the run defines `print_sys = print` and otherwise leaves TDC's logic unchanged.
* Compute was CPU only (8 cores, well under an hour in total). The protocol's pre-run reading of the ADMET-AI table's AUROC (0.9247) as a random-split test was an assumption, withdrawn in amendment 2; nothing depends on it.

## What would settle it

* A test set that neither model has seen, meeting at least the protocol floor (300 molecules, 30 hits, 30 non-hits) and preferably much larger. On the 280-molecule set the interval on the difference was about 0.08 wide in AUROC. Sources not available to this run: ToxCast and the Tox21 10K tables with their own calls, or new measurements.
* The same check against every other TDC table ADMET-AI trains on (the stricter version of L), which was not built.
* The ADMET-AI authors' split files, which would show exactly which molecules each checkpoint saw.
* A comparison with ADMET-AI v1 as published, if its checkpoints and splits can be obtained.

## Files

Aggregate results only are published here. The run's per-molecule scores, the rebuilt pool and the derived tables come from Tox21 data whose redistribution terms are provisional (see `DATA_PROVENANCE.md` in the `mito/` folder of this repository), so they are not included.
