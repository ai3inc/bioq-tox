# BioQ-Hemo trained on DBAASP only, against the pooled recipe

Run date: 2026-12-02. Frozen protocol and amendments: [PROTOCOL.md](PROTOCOL.md).

## Question

The BioQ service's model is fitted on a pool that includes sources whose terms are unclear (see `DATA_PROVENANCE.md`). The released model is fitted on DBAASP only. Can the DBAASP-only recipe do the same job without losing performance that matters? "Do not replace" was an acceptable outcome. Nothing was deployed, swapped or published by this work.

## Short answer

* **On DBAASP labels, no loss was measured.** The DBAASP-only recipe (C1) scores AUROC 0.760 against 0.721 for the pooled recipe (S), paired difference +0.039 [+0.015 to +0.064]. A second DBAASP-only variant (C2, with extra censored DBAASP rows) shows +0.017 [-0.011 to +0.049].
* **On TIGER labels, it is a tie** (exploratory, 816 of the 2,035 peptides): C1 minus S is -0.001 [-0.029 to +0.028]. A loss of up to about 0.03 AUROC cannot be excluded.
* **The label source matters.** The held-out peptides are DBAASP-measured, which favours arms trained on DBAASP rows. This design cannot separate that from a real gain. Scored against the second labeller's labels, the apparent gain disappears.

So the supportable reading is "not worse on the labels we can check, tied on the second labeller", not "better".

**No rank or superiority claim is supported beyond that: nothing here shows that the DBAASP-only recipe is better than the pooled recipe in general, and the "better" verdict of the pre-set rule holds only for DBAASP labels.**

## What was measured

* **Arms** (the same protocol and held-out peptides for every arm):
  * **S**: the pooled recipe (the service's training recipe on its pool), refit inside each cross-validation fold. This is the recipe on a recorded version of the pool, not the served weights, which cannot be scored out-of-fold. The size and per-source composition of the pool are not published.
  * **C1**: the DBAASP-only recipe, exactly the rows and rule of the released model (2,035 peptides, 694 hemolytic).
  * **C2**: C1 plus DBAASP measurements read as censored bounds (2,381 new peptides, 192 hemolytic; 4,416 rows in total, 886 hemolytic). Each such row votes on which side of 100 uM the HC50 lies, assuming a monotone dose response (rules in the protocol).
  * All arms use the public `biotox` recipe: a composition logistic head, five forests of 500 trees on ESM-2 650M embeddings, and a blend of 0.2 and 0.8 through quantile grids of a label-free reference population (the same 2,000 DBAASP sequences for every arm). Only the training rows differ.
* **Held-out peptides (EVAL).** The DBAASP human-erythrocyte table of the model card: 2,035 peptides, 694 hemolytic (hemolytic means median HC50 of 100 uM or less). Whole clusters (single linkage at 0.60 identity, 1,125 clusters) go to five folds. Three fold seeds (20261201, 20261202, 20261203). Every peptide is scored out-of-fold once per seed, and the reported value is the mean over the three seeds.
* **Purge, the same rule for every arm.** In each fold, a training row is removed if it is a held-out peptide or a near-duplicate (90% identity or more, by either of two rules) of any held-out peptide of that fold. C1 trains on about 1,490 to 1,540 peptides per fold and C2 on about 3,700 to 3,800 after the purge.
* **Bands.** "New": the held-out peptide's best identity to the union of the arms' training rows is below 0.60 (1,706 to 1,709 peptides per seed). "Related": 0.60 to 0.99 (326 to 329 per seed).
* **Statistics.** AUROC primary, AUPRC (average precision) secondary. Cluster bootstrap over EVAL's 0.60-clusters, 2,000 resamples, seed 20261201, the same resample for every arm and seed. Differences are formed inside each resample (paired). 95% interval = 2.5th and 97.5th percentiles. No multiplicity adjustment.
* **Decision rule (fixed before the run).** D = AUROC of C minus AUROC of S. *Acceptable to replace*: lower bound of D overall of -0.03 or more, and lower bound of D in the new band of -0.05 or more. *Better*: acceptable, and the overall lower bound above 0. Otherwise *do not replace*. If both C1 and C2 pass, the choice between them is made on C2 minus C1 only when its interval excludes 0; otherwise C1 is the default.

## Results: hemolysis, primary run (full five-forest recipe)

2,035 peptides, 694 hemolytic, mean over three seeds. Primary-run status was fixed in amendment 6, before any hemolysis score was seen.

| arm | band | AUROC [95% CI] | AUPRC [95% CI] |
|---|---|---|---|
| S | all | 0.7211 [0.6833 to 0.7570] | 0.5562 [0.5056 to 0.6117] |
| S | new | 0.7237 [0.6827 to 0.7618] | 0.5435 [0.4941 to 0.6004] |
| S | related | 0.7208 [0.6480 to 0.8019] | 0.6302 [0.5044 to 0.7535] |
| C1 | all | 0.7603 [0.7292 to 0.7940] | 0.6315 [0.5848 to 0.6773] |
| C1 | new | 0.7680 [0.7343 to 0.8020] | 0.6290 [0.5815 to 0.6762] |
| C1 | related | 0.7160 [0.6445 to 0.8029] | 0.6499 [0.5311 to 0.7759] |
| C2 | all | 0.7380 [0.7007 to 0.7770] | 0.6169 [0.5668 to 0.6698] |
| C2 | new | 0.7570 [0.7242 to 0.7918] | 0.6176 [0.5662 to 0.6717] |
| C2 | related | 0.6703 [0.5878 to 0.7851] | 0.6360 [0.5049 to 0.7679] |

Paired differences:

| pair | band | AUROC diff [95% CI] | AUPRC diff [95% CI] |
|---|---|---|---|
| C1 minus S | all | +0.0393 [+0.0146 to +0.0640] | +0.0753 [+0.0409 to +0.1079] |
| C1 minus S | new | +0.0442 [+0.0219 to +0.0674] | +0.0854 [+0.0522 to +0.1166] |
| C1 minus S | related | -0.0048 [-0.0710 to +0.0623] | +0.0198 [-0.0602 to +0.0986] |
| C2 minus S | all | +0.0169 [-0.0111 to +0.0488] | +0.0607 [+0.0263 to +0.0940] |
| C2 minus S | new | +0.0333 [+0.0067 to +0.0619] | +0.0740 [+0.0401 to +0.1069] |
| C2 minus S | related | -0.0506 [-0.1165 to +0.0370] | +0.0059 [-0.0692 to +0.0857] |
| C2 minus C1 | all | -0.0224 [-0.0456 to -0.0019] | -0.0146 [-0.0383 to +0.0081] |
| C2 minus C1 | new | -0.0109 [-0.0257 to +0.0041] | -0.0114 [-0.0338 to +0.0111] |
| C2 minus C1 | related | -0.0457 [-0.0898 to +0.0106] | -0.0139 [-0.0706 to +0.0504] |

Diagnostic arms, AUROC on all rows:

| arm | ESM forest alone | composition head alone |
|---|---|---|
| S | 0.7170 [0.6800 to 0.7528] | 0.6503 [0.6090 to 0.6914] |
| C1 | 0.7553 [0.7241 to 0.7884] | 0.6900 [0.6538 to 0.7259] |
| C2 | 0.7305 [0.6920 to 0.7695] | 0.7044 [0.6727 to 0.7373] |

**Verdicts by the pre-set rule.** C1: *better* (overall D +0.0393, lower bound +0.0146; new band D +0.0442, lower bound +0.0219; the new band was viable in every seed). C2: *acceptable to replace* (overall lower bound -0.0111; new band lower bound +0.0067). Between the two, C2 minus C1 has an overall interval that excludes 0 on the negative side, so C1 is the default candidate.

The related band is small (326 to 329 peptides) and shows no clear difference for C1 minus S; its interval is wide.

**Sensitivity: one 500-tree forest per fit** (a compute shortcut tried first, see amendments 5 to 7). Same verdicts. S 0.7202, C1 0.7587, C2 0.7363 overall. C1 minus S +0.0384 [+0.0148 to +0.0626] overall and +0.0453 [+0.0230 to +0.0681] in the new band. C2 minus S +0.0161 [-0.0125 to +0.0478] overall and +0.0329 [+0.0062 to +0.0617] in the new band. C2 minus C1 -0.0224 [-0.0438 to -0.0024] overall. Disclosure (amendment 7): this sensitivity run was analysed before the primary run finished. Nothing was changed after reading it, and if the two had disagreed the primary run would have governed.

## Exploratory: the same scores against TIGER labels

Added in amendment 8, not part of the decision rule. Of the 2,035 held-out peptides, 816 are also listed by TIGER with a human red-cell HC50 (418 hemolytic by TIGER, 488 clusters). On these, the DBAASP label and the TIGER label agree for 82.0%. The same out-of-fold scores were re-scored against TIGER labels, with the same paired cluster bootstrap.

| | S | C1 | C2 |
|---|---|---|---|
| AUROC on TIGER labels | 0.7772 [0.7428 to 0.8127] | 0.7766 [0.7415 to 0.8123] | 0.7520 [0.7084 to 0.7968] |
| AUROC on DBAASP labels, same 816 peptides | 0.7536 [0.7075 to 0.7997] | 0.7902 [0.7484 to 0.8323] | 0.7414 [0.6813 to 0.8046] |

| pair | on TIGER labels | on DBAASP labels, same peptides |
|---|---|---|
| C1 minus S | -0.0006 [-0.0291 to +0.0283] | +0.0366 [+0.0033 to +0.0681] |
| C2 minus S | -0.0252 [-0.0650 to +0.0143] | -0.0122 [-0.0599 to +0.0351] |
| C2 minus C1 | -0.0246 [-0.0588 to +0.0068] | -0.0488 [-0.0991 to -0.0079] |

The pooled recipe scores higher on TIGER labels than on DBAASP labels for these peptides, and the DBAASP-only recipe scores lower. The C1 lead shown on DBAASP labels (+0.0366 [+0.0033 to +0.0681] on these 816 peptides) is gone on TIGER labels. The C2 interval on TIGER labels reaches down to -0.0650.

## Secondary: the experimental cytotoxicity head

Same design on the human-cell cytotoxicity table of the model card (1,485 peptides, 719 positive, 924 clusters). S here is the served cell rule applied to all DBAASP rows (1,948 peptides, 955 positive), which is already DBAASP-only; C1 is the card's 50%-effect rule (1,485); C2 adds 437 censored rows (40 positive). All three use DBAASP data only, so a replacement was not needed for licence reasons. This head is experimental and was analysed for information.

| arm | AUROC (all) [95% CI] | AUPRC (all) [95% CI] |
|---|---|---|
| S | 0.6670 [0.6332 to 0.7001] | 0.6518 [0.6044 to 0.6991] |
| C1 | 0.6939 [0.6595 to 0.7282] | 0.6716 [0.6209 to 0.7277] |
| C2 | 0.7006 [0.6658 to 0.7339] | 0.6858 [0.6377 to 0.7381] |

| pair | band | AUROC diff [95% CI] | AUPRC diff [95% CI] |
|---|---|---|---|
| C1 minus S | all | +0.0269 [-0.0011 to +0.0549] | +0.0198 [-0.0096 to +0.0505] |
| C1 minus S | new | +0.0261 [-0.0020 to +0.0555] | +0.0170 [-0.0127 to +0.0488] |
| C2 minus S | all | +0.0335 [+0.0071 to +0.0585] | +0.0340 [+0.0050 to +0.0625] |
| C2 minus S | new | +0.0343 [+0.0075 to +0.0604] | +0.0345 [+0.0047 to +0.0633] |
| C2 minus C1 | all | +0.0066 [-0.0050 to +0.0177] | +0.0142 [-0.0021 to +0.0292] |

By the same rule, C1 is *acceptable* and C2 is *better*.

## Rebuild fidelity

C1 fitted on all 2,035 rows was compared with the released weights on 9,554 probe sequences. The blend scores have Spearman 0.9955. The composition head differs by at most 3.8e-06. The largest absolute differences are 0.267 for the ESM forest and 0.312 for the blend, so the rebuild is close but not bit-identical. The flag threshold is 0.7806 for the rebuild against 0.7800 for the released model.

## Contamination and leak verdict

* **Training rows against held-out peptides: CLEAN by the 0.90 rule, for every arm.** The cross-validation code removes, for each fold, the held-out peptides and all their near-duplicates from every arm's training rows, so a pool with more rows never sees the fold's clusters. The S arm cannot see a held-out peptide's own labels from any source.
* **Remote homologs remain.** Identity for clusters and bands is the model card's contiguous-block lower bound, and near-duplicates are purged by it and by a stricter alignment rule. Related training sequences at 0.60 to 0.90 are present, and 326 to 329 held-out peptides per seed are in the related band.
* **ESM-2 pre-training** (UniRef50) can contain any peptide. It is equal for all arms and was not controlled.
* **Label source.** EVAL labels, clusters, and the C1 and C2 training labels all come from one database (DBAASP) and one rule. The held-out peptides therefore favour arms trained on DBAASP rows over arms trained on other labellers' rows. S is hurt by this and C1 and C2 helped, and the design cannot separate that from a true gain. Cross-source label agreement of 82 to 89% (from an earlier internal survey; 82.0% on the 816 peptides here) is a ceiling on every number on this page.

## Limits

* S is the recipe on a recorded version of the pool, not the served weights. S's training labels for EVAL peptides outside the held-out fold are the pool's pooled labels, not the DBAASP labels. The served composition head was fitted on an older pool and is not reproducible row by row, so S's composition head is refit on the recorded version.
* The TIGER check is exploratory, covers only the 816 peptides that TIGER also lists, and was defined after the 500-tree run had been analysed. The pooled recipe was itself fitted partly on rows from other labellers, including TIGER-derived rows, so TIGER labels are not a neutral external check for S either. This page cannot say which label source is closer to the truth.
* The cross-validation uses three fold seeds; the intervals come from resampling clusters, not from re-training.
* The censored-row rule for C2 assumes a monotone dose response. DRAMP 5.0 was not used (only the DRAMP 3.0 files could be retrieved quickly, and it was not substituted).
* No evaluation on peptides outside DBAASP exists in a licence-clean form, so a fully independent check was not possible here.
* No model files from this run are published, and nothing was deployed.

## What would settle it

* Measured human-erythrocyte HC50 values for peptides in no arm's training data and not labelled by DBAASP or by any source in the pool: new measurements, or publications after the training cut-offs. Only that separates "better recipe" from "same labeller".
* A decision on which label source the product should match, since the answer to "better" changes with it (DBAASP: +0.039 for C1; TIGER: -0.001).
* More peptides with labels from two independent labellers than the 816 here, and ideally a pre-registered second comparison on them. On TIGER labels the C1 minus S interval spans about 0.06 AUROC.
* The served weights scored on a time split (peptides added after the pool was frozen), instead of a refit recipe.

## Files

Aggregate numbers only. No peptide sequences, per-peptide scores, training lists or per-source row counts of the service pool are published here.
