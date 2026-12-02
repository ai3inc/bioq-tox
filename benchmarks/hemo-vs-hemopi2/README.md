# BioQ-Hemo against HemoPI 2.0 on peptides left after purging

Run date: 2026-12-02. Frozen protocol and amendments: [PROTOCOL.md](PROTOCOL.md).

## Short answer

No clear difference between BioQ-Hemo and HemoPI 2.0 was measured.

The protocol asked for a primary test set: every peptide with a measured human-erythrocyte HC50 that we could find, after removing everything any arm was trained on. **That set had 0 peptides.** Every candidate from the two sources with measured values (TIGER and QMAP) is within 90% identity of something in the training or reference data of at least one arm.

Two reduced sets were therefore defined after the purge counts were seen (and before any score existed): R1 (84 peptides) and R2 (82 peptides). Both are post-hoc relative to the primary analysis and are exploratory in that sense. On both, the paired AUROC difference between BioQ-Hemo and HemoPI 2.0 has an interval that includes 0. The intervals are wide (0.26 on R2 and 0.30 on R1 from lower to upper bound).

HLPpred 2.0, the second competitor, was **not run**: it was killed for lack of memory (see Limits). No number for it exists.

**No rank or superiority claim between BioQ-Hemo and HemoPI 2.0 is supported by these data.**

## What was measured

Task: classify a peptide of 6 to 39 standard residues as hemolytic or not for human red blood cells, from sequence only. Positive means a median HC50 of 100 uM or less. Every model was used as published or as served; nothing was tuned.

| arm | what was run | training data (as documented) |
|---|---|---|
| A1 BioQ-Hemo, pooled model | the model behind the BioQ service (its weights are not released), run through the public `biotox` package. Output: blended rank score. | the service's pool, which includes DBAASP, Hemolytik 2, the HemoPI 2 cross-validation set and TIGER-derived rows (see `DATA_PROVENANCE.md`). Size and per-source composition of the pool are not published. |
| A2 BioQ-Hemo, DBAASP-only | the released weights, `models/biotox-dbaasp-v1` | DBAASP only: 2,035 labelled peptides plus 7,519 label-free reference sequences |
| A3 HemoPI 2.0 | unmodified `hemopi2` PyPI wheel 1.3 (GPL-3.0), separate process on a disposable pod. Default model (Hybrid2: ESM2-t6 + MERCI) is the arm's score. A3b, the secondary variant (RF + MERCI), was also run. | 1,926 peptides (DBAASP v3 + Hemolytik 1; 1,540 cross-validation + 386 independent). Whether the final model was refit on all 1,926 is not stated in the paper, so both parts are excluded. |
| A4 HLPpred 2.0 | unmodified repository (MIT) with the published models | the HemoPI 2 split. **Not run to a score.** |
| A5 composition-only (DBAASP-only) | the 26-feature composition head of the released model, no ESM | DBAASP only |
| A6 composition-only (pooled model) | the composition head of the pooled model alone | as A1 |
| A7 length-only | score = minus length. The sign was fixed before testing from the DBAASP held-out clusters. | none |

No code or weights of HemoPI 2.0 were copied into any AI3 repository. BioQ arms were scored first and their raw scores saved before any competitor score was looked at. The ESM-2 embeddings computed on the pod reproduce the stored reference vectors of the service (minimum cosine 0.99999988 to ten stored vectors, maximum relative L2 difference 5.05e-07).

Statistics: AUROC primary, AUPRC secondary. Paired bootstrap, 2,000 resamples of the test peptides, the same indices for every arm, seed 20261202, percentile 95% intervals. No multiplicity adjustment. "Ahead" means the paired AUROC interval lies entirely above 0 and the AUPRC point difference has the same sign; otherwise "no clear difference". A rank statement needs every adjacent pair to be "ahead", and a superiority statement for BioQ-Hemo needs "ahead" of every competitor and of the composition baseline. A set is viable only with at least 60 peptides and 15 in each class.

## The purge, and why the primary set is empty

A candidate peptide is removed if it matches any training or reference sequence of any arm by exact equality or by near-duplicate (90% identity or more by the alignment rule in the protocol, or a contiguous substring of 8 or more residues). The reference set for the pooled model and for the DBAASP-only model is deliberately wide: a sequence either model saw in any role counts.

Sources whose labels come from a stated numeric HC50 on human erythrocytes (Tier A):

| source | rows | length 6 to 39, standard residues | removed by the pooled model's sets | removed by the DBAASP-only sets | removed by the HemoPI 2 set | removed by the HLPpred 2 set | survive all four |
|---|---|---|---|---|---|---|---|
| TIGER | 1,165 | 1,112 | 1,112 | 981 | 809 | 809 | 0 |
| QMAP | 1,374 | 1,274 | 1,179 | 1,274 | 1,025 | 1,025 | 0 |

The TIGER file is itself part of the pooled model's reference set, so the 1,112 in its column is by construction. The primary set P is empty.

Sources that give only a binary label (Tier B, for example PepBenchmark, the LysePred, HEPAD and ConsAMPHemo data files) left 4,853 candidates before near-duplicate collapsing and 4,724 after (41 labelled hemolytic, 4,683 not). They were judged **inadmissible**: the survivors are not Hemolytik 2 or DBAASP records (those are in the reference set) and read as sampled background sequences (the documented negative-sampling pool of PepBenchmark, random UniProt negatives of HLPpred-Fuse, background peptides of ConsAMPHemo S3), not as peptides with a measured hemolysis result. By the protocol's rule 3.4 (negatives must be measured peptides) they are not a test set. Other files were excluded in advance for the same reason (UniProt-sampled negatives).

The two reduced sets, defined in amendment 2 from Tier A candidates after merging TIGER and QMAP (37 label conflicts between sources were dropped, near-duplicates collapsed):

| set | clean for | arms scored | n | hemolytic / not | base rate | source |
|---|---|---|---|---|---|---|
| R1 | pooled model, HemoPI 2, HLPpred 2 | A1, A3, A3b, A6, A7 | 84 | 62 / 22 | 0.74 | all QMAP |
| R2 | DBAASP-only, HemoPI 2, HLPpred 2 | A2, A3, A3b, A5, A7 | 82 | 30 / 52 | 0.37 | all TIGER |

An arm whose training or reference sequences contain the peptides of a set is not scored on it, because that would be leakage in its favour. So **A1 and A2 can never be compared with each other on the same peptides**, and numbers on R1 and R2 are not comparable across sets: different source, different base rate, different length profile (median length 22 on R1 and 13 on R2).

How close the remaining peptides are to the training and reference data of the arms scored on each set (nearest identity, a lower bound because seeding by 3 residues can miss some pairs):

| set | median | quartiles | share at 0.60 or more | share at 0.75 or more | maximum |
|---|---|---|---|---|---|
| R1 | 0.686 | 0.500 to 0.769 | 60.7% | 32.1% | 0.889 |
| R2 | 0.750 | 0.649 to 0.837 | 82.9% | 56.1% | 0.889 |

Nothing is at 0.90 or above by construction, but most peptides keep a related training sequence. Remote homologs remain.

## Results

### R1: 84 peptides (62 hemolytic, 22 not; base rate 0.74)

| arm | AUROC [95% CI] | AUPRC [95% CI] |
|---|---|---|
| A1 BioQ-Hemo, pooled model | 0.741 [0.607 to 0.859] | 0.867 [0.767 to 0.958] |
| A3 HemoPI 2.0 (default, Hybrid2) | 0.636 [0.503 to 0.762] | 0.841 [0.748 to 0.921] |
| A3b HemoPI 2.0 secondary variant (RF + MERCI), exploratory | 0.605 [0.470 to 0.737] | 0.829 [0.735 to 0.913] |
| A6 composition-only head of the pooled model | 0.488 [0.337 to 0.641] | 0.734 [0.620 to 0.863] |
| A7 length only (pre-registered sign, minus length) | 0.302 [0.175 to 0.443] | 0.637 [0.528 to 0.773] |
| A7f length only, sign flipped (plus length), exploratory | 0.698 [0.557 to 0.825] | 0.858 [0.769 to 0.934] |

| paired difference | AUROC diff [95% CI] | AUPRC diff [95% CI] | reading (AUROC) |
|---|---|---|---|
| A1 minus A3 | +0.105 [-0.048 to +0.255] | +0.027 [-0.044 to +0.111] | no clear difference |
| A1 minus A6 | +0.254 [+0.107 to +0.412] | +0.133 [+0.046 to +0.225] | ahead |
| A1 minus A7 | +0.439 [+0.247 to +0.616] | +0.230 [+0.104 to +0.342] | ahead (but the pre-registered sign of A7 turned out wrong on this set) |
| A3 minus A6 | +0.149 [-0.017 to +0.319] | +0.106 [+0.019 to +0.186] | no clear difference |
| A1 minus A3b (exploratory) | +0.136 [-0.018 to +0.289] | +0.038 [-0.042 to +0.131] | no clear difference |
| A1 minus A7f (exploratory) | +0.044 [-0.142 to +0.231] | +0.010 [-0.086 to +0.112] | no clear difference |
| A3 minus A7f (exploratory) | -0.061 [-0.245 to +0.123] | -0.017 [-0.098 to +0.069] | no clear difference |

### R2: 82 peptides (30 hemolytic, 52 not; base rate 0.37)

| arm | AUROC [95% CI] | AUPRC [95% CI] |
|---|---|---|
| A2 BioQ-Hemo, DBAASP-only released weights | 0.687 [0.560 to 0.803] | 0.559 [0.402 to 0.733] |
| A3 HemoPI 2.0 (default, Hybrid2) | 0.597 [0.464 to 0.722] | 0.463 [0.331 to 0.665] |
| A3b HemoPI 2.0 secondary variant (RF + MERCI), exploratory | 0.563 [0.435 to 0.690] | 0.429 [0.306 to 0.620] |
| A5 composition-only (DBAASP-only) | 0.693 [0.572 to 0.805] | 0.531 [0.382 to 0.717] |
| A7 length only (pre-registered sign, minus length) | 0.360 [0.240 to 0.488] | 0.322 [0.227 to 0.461] |
| A7f length only, sign flipped (plus length), exploratory | 0.640 [0.512 to 0.760] | 0.526 [0.383 to 0.702] |

| paired difference | AUROC diff [95% CI] | AUPRC diff [95% CI] | reading (AUROC) |
|---|---|---|---|
| A2 minus A3 | +0.090 [-0.035 to +0.222] | +0.096 [-0.069 to +0.231] | no clear difference |
| A2 minus A5 | -0.006 [-0.088 to +0.078] | +0.028 [-0.068 to +0.120] | no clear difference |
| A2 minus A7 | +0.327 [+0.169 to +0.480] | +0.236 [+0.100 to +0.373] | ahead (pre-registered sign of A7 was wrong here too) |
| A3 minus A5 | -0.096 [-0.213 to +0.015] | -0.068 [-0.182 to +0.076] | no clear difference |
| A2 minus A3b (exploratory) | +0.124 [+0.001 to +0.256] | +0.129 [-0.016 to +0.254] | ahead by the rule, but the AUROC interval only just excludes 0, the AUPRC interval includes 0, and A3b is a secondary variant |
| A2 minus A7f (exploratory) | +0.047 [-0.133 to +0.240] | +0.032 [-0.175 to +0.242] | no clear difference |
| A3 minus A7f (exploratory) | -0.043 [-0.229 to +0.148] | -0.063 [-0.234 to +0.122] | no clear difference |

### How to read these

* Against HemoPI 2.0 (default variant), BioQ-Hemo's point estimates are higher on both sets (+0.105 on R1, +0.090 on R2), and in both cases the interval includes 0. That is "no clear difference", not a lead.
* On R1 the pooled model is ahead of its own composition-only head, so the ESM part appears to add something there. On R2 the DBAASP-only model and its composition-only head are indistinguishable (-0.006 [-0.088 to +0.078]).
* Length alone is competitive. The pre-registered sign for the length-only baseline (score = minus length, fixed from the model card's length-only AUROC of 0.445 on DBAASP held-out clusters) gave AUROC far below 0.5 on both sets, because on these sets longer peptides are more often hemolytic. With the sign flipped after seeing the data (exploratory), length alone scores 0.698 on R1 and 0.640 on R2, and no model is clearly ahead of it. Median length of hemolytic and non-hemolytic peptides: 22.5 and 18.0 on R1, 13.5 and 12.0 on R2.
* The "ahead" rows against length with the pre-registered sign should not be read as evidence of a useful model, for the reason above.

## Contamination and leak verdict

| arm | R1 | R2 |
|---|---|---|
| A1 pooled model | CLEAN by the 90% identity rule against its pool and reference lists | not scored (R2's peptides are in its reference sets) |
| A2 DBAASP-only | not scored (R1's peptides are in its reference list) | CLEAN by the same rule against DBAASP, including its label-free reference list |
| A3 HemoPI 2.0 | CLEAN against its documented 1,926 peptides (both parts excluded) | same |
| A5, A6 composition heads | A6 clean as A1 | A5 clean as A2 |
| A4 HLPpred 2.0 | not scored | not scored |

What these verdicts do not cover:

* ESM-2 was pre-trained on UniRef50, which can contain any test peptide. This holds for A1, A2 and the ESM2-t6 variant of HemoPI 2.0 alike and was not controlled.
* The purge works on sequence similarity to the files we can read. HemoPI 2.0's final refit, the TIGER subset in the pooled model's pool, and any unrecorded source are approximated by the documented files. Leakage through them cannot be excluded.
* The remaining peptides still have related training sequences (table above).

## Limits

* **Post-hoc sets.** R1 and R2 were defined after the purge counts, including class counts, were seen (amendment 2). They exist because the primary set was empty.
* **Small sets, wide intervals, no multiplicity adjustment.** With several pairs, an interval that only just excludes 0 is weak.
* **Different sources and base rates** on R1 (all QMAP) and R2 (all TIGER). QMAP is itself built from DBAASP records. Results do not transfer between the two sets, and the two BioQ-Hemo models were never scored on the same peptides.
* **Labels differ between sources.** HemoPI 2.0 and HLPpred 2.0 use the same 100 uM cut, but their data are "mammalian red cells, averaged over replicates and ranges". Ours is human erythrocytes, median. Hemolysis assays differ in donor, buffer and cell fraction; none is harmonised.
* **HLPpred 2.0 not run.** Setup completed as documented, but the process was killed (exit 137, out of memory) while loading ESM-2 3B in 32-bit precision on a 15.7 GB pod. Its README states about 21 GB of host RAM. No swap could be enabled, CPU pod sizes stop at 16 GB, and no GPU was available. Per the protocol the arm is reported as not run and was not replaced.
* **No third competitor.** ConsAMPHemo, HEPAD, LysePred, tAMPer and ToxiPep need wrappers, an old Python environment or a structure pipeline, and each defines its label differently. Adding one would also need its training set added to the purge.
* **Exploratory rows.** Amendment 5 adds exploratory rows after BioQ and HemoPI 2.0 scores existed (A7f and A3b pairs); the pre-registered pairs and rules did not change.
* Findings hold only for peptides that survive the purge and say nothing about peptides unlike them.

## What would settle it

* New measurements, or publications after the training cut-offs, of human-erythrocyte HC50 for peptides that appear in no arm's training or reference data, with enough peptides in each class. On the sets here the paired AUROC intervals are roughly plus or minus 0.15 wide.
* The HemoPI 2.0 authors' statement of which peptides the final model was fitted on.
* HLPpred 2.0 run on a machine with the memory it needs, scored on the same peptides.
* Both BioQ-Hemo models scored on the same peptides, which needs a source that neither the pooled model nor the DBAASP-only model saw. Today no public measured set is clean for both.

## Files

Aggregate numbers only. No peptide sequences, per-peptide scores, test-set files or competitor data files are published here.
