# Protein toxin-likeness: pre-registered protocol

Written 2026-12-01, committed BEFORE any validation or test score of any model was computed (only counts of the data had been seen).
The commit that contains this file, the freeze record at the bottom and `selected.json` (written after validation, before the test) are the evidence of the order.

## Question
Does a protein of 36 to 1000 residues look like a known natural toxin (UniProtKB keyword KW-0800)? The answer is a screening signal for BioQ's toxicity check.
It is not proof of toxicity, and not proof of safety: a toxin family nobody has annotated is invisible to it.

## Data
UniProtKB/Swiss-Prot, reviewed entries only, from https://rest.uniprot.org (CC BY 4.0). Release, download date, query and file hash are in `DATA_PROVENANCE_TOXIN.md`.
* Positive = KW-0800 (Toxin). Negative = reviewed entry without it. Labels are those of the downloaded release for every entry, old ones included
  (an old entry that was given KW-0800 later is a positive in the training data: hindsight on the training side, none on the test labels' side).
* Drop fragments, any residue outside the 20 standard ones, length outside 36 to 1000. Keep each identical sequence once (earliest entry);
  drop a non-toxin whose sequence equals a toxin's.
* Negatives are sampled to match the positives, separately for entries created up to 2022-12-31 (`pre`) and from 2023-01-01 (`post`):
  per (taxon group, length bin) up to 10 negatives per positive, in three tiers (same taxon group; same super-group; any organism; length bin always matched).
  Non-toxin proteins of venomous animals and toxin-producing bacteria are in tier 1. The realised ratio and the tier of every negative are recorded.
  Matching is imperfect on purpose-built grounds: reviewed non-toxins of snakes, scorpions and cone snails are rare, so tiers 2 and 3 are used and a
  taxonomy shortcut remains. It is measured below, not assumed away.
* Extra evaluation tables: `natural_post` (every entry created after 2022-12-31 that passes the filters, with the natural toxin prevalence)
  and `background` (5000 random non-toxins created up to 2022-12-31 that are not in the matched sample: typical proteins).

## Splits
1. Cluster everything (matched sample, natural_post, background) with MMseqs2 at 30% identity: `easy-cluster --min-seq-id 0.30 -c 0.8 --cov-mode 0 -s 7.5`.
2. Fold = SHA-256 of `20261201:<cluster representative>` mapped to [0,1): below 0.70 train, 0.70 to 0.85 validation, above 0.85 cluster-test. A cluster is never divided.
3. One model per scoring rule, trained on `pre` and fold=train. Validation = `pre` and fold=val. Model selection and every threshold use the validation set only.
4. Two tests, each used ONCE, after the rule and thresholds are frozen in `selected.json`:
   * TIME TEST: every entry created from 2023-01-01 (positives and negatives; also reported on the matched subset).
   * CLUSTER TEST: `pre` and fold=test.
5. Novelty bands: for every validation or test sequence, `ident_q` = fident x qcov of its best MMseqs2 hit among the training sequences of EITHER label
   (`mmseqs search -s 7.5 -e 1e-3 --max-seqs 500 -a`, no hit = 0). Bands: < 0.30, 0.30-0.60, 0.60-0.90, >= 0.90.
   ident_q is the fraction of the query that is identical to the hit; a short local match scores low.

## Arms (candidates) and baselines
Model candidates (only these can be selected):
* H, homology: score = largest `ident_q` to a training TOXIN (0 without a hit). Also returned: the best hit's accession and identity.
* LR, learned: ESM-2 650M (`facebook/esm2_t33_650M_UR50D` @ `08e4846e537177426273712802403f7ba8261b6c`), layer 33, mean over residues excluding CLS and EOS, float32;
  standardised, logistic regression, class_weight balanced, C in {0.001, 0.01, 0.1}.
* RF, learned: five random forests of 500 trees (seeds 20261127, 11, 23, 37, 41), min_samples_leaf 3, balanced, on the same embeddings.
* Blends B(H,LR) and B(H,RF): w * g_H(H) + (1 - w) * g_L(L) with w in {0.25, 0.5, 0.75}; g_X is the empirical CDF of that arm's score on the validation NEGATIVES (mid-rank ties).
Baselines (reported, never selected): length only (logistic on log L and log L squared); composition (20 residue fractions + length, logistic);
composition forest (residue + dipeptide fractions + length, 500 trees); taxonomy only (logistic on the bag of lineage names); taxonomy + length;
1-NN over both labels (best toxin ident_q minus best non-toxin ident_q); random scores.

## Selection rule (fixed now)
Criterion C = mean of the validation AUROC in the bands < 0.30 and 0.30-0.60 (each band computed on validation sequences banded as above).
The candidate (family and hyper-parameters) with the highest C is chosen; if a simpler candidate is within 0.005 of the best C it is chosen instead.
Simplicity order: H, LR, RF, B(H,LR), B(H,RF). Hyper-parameters (C, w) are chosen the same way within a family.

## Calls (fixed now; the numbers come from the validation negatives)
The reported score of the chosen rule is the empirical CDF of its raw score over the validation negatives (score 0.99 = higher than 99% of validation non-toxins).
* flag: score >= 0.99 (about 1% of validation non-toxins); unsure: 0.95 to < 0.99; clear: below 0.95.
* out_of_domain: embedding Mahalanobis distance (training mean, shrinkage-regularised covariance) above the 99.5th percentile of the validation sequences. Overrides the others.
For every arm, recall is also reported at the arm's own threshold for a false-positive rate of 1% and of 5% (threshold = the 99th / 95th percentile of validation negatives).

## What is reported on the tests (all with 95% CIs from a cluster bootstrap: 2000 resamples of the 30% clusters, within the band)
AUROC and AUPRC (with the prevalence, which is the AUPRC of a random score) per band and pooled, for every candidate and baseline side by side;
recall and realised false-positive rate at the 1% and 5% thresholds per band; the paired AUROC difference of the chosen rule against H per band
(the learned arm "adds something" in a band only if that interval excludes 0); AUROC by length bin; AUROC against tier-1 negatives only;
flag rate on `background` and on the natural non-toxins of the time test; out_of_domain rate on validation, on uniform-random sequences and on
composition-preserving shuffles of non-toxins (never of toxins).
Bands with fewer than 10 positives or fewer than 10 negatives are shown with their n and no interval claim.

## Peptides of up to 35 residues (secondary, only if time allows)
ToxinPred 3.0 (the live service, GPL-3.0 program run unmodified) is run on the same sequences as our rule: (a) the 36-100 residue part of the time test, to see at which length it
stops beating us; (b) reviewed peptides of 10-35 residues created from 2023-01-01. The handover length is read from (a) and (b); no other data is used.

## What would count as a poor result (written before the numbers)
If the chosen rule's AUROC on the time test in the < 0.30 band has a lower confidence bound below 0.60, the model has no usable signal on sequences unlike
anything it was built from, and the service says so (`applicability: out`). If H is within the interval of the chosen rule in every band below 0.60,
the learned arm adds nothing there and the model card says so.

## Amendments made before the first validation score
1. The forest arm is scored through the flat arrays that are exported (`biotox.heads.FlatForest`), so that the evaluated model and the shipped model are the same object.
2. If a forest is selected the exported file may be large; it is stored with compact integer indices and published as a release asset if it is above 100 MB.

## Freeze record
Data build, clustering, folds and the MMseqs2 searches of validation, test and background sequences against the training set were done BEFORE any model was fitted or scored.
* UniProt release 2026_04 (04-November-2026), downloaded 2026-12-01T11:52:54Z, `(reviewed:true)`, 576,073 entries, file sha256 `b1a9166966e429b25c1249f69b5a7bd6031a24fe20645fbbefbdc099f125b67e`.
* After the filters and the duplicate rule 454,834 entries remain; matched sample: 5,509 toxins and 50,381 negatives (pre-cutoff 9.36 negatives per toxin, post-cutoff 5.12:
  the post-cutoff pool of non-toxins is small); natural_post: 278 toxins and 6,097 non-toxins; background: 5,000 non-toxins. 19,556 clusters.
* Sets: train 38,083 (3,882 toxins); validation 7,555 (947); cluster test 8,550 (402); time test 6,375 (278); background 5,000.
* sha256: dataset.tsv `84972a15ce1997b2fca0cbca40efdc34a8ebe39f1b26a3bf626140750d7fae07`, natural_post.tsv `ddd6f6000eccfe41ea32fdd849ba5cdda46bbadec3b3231a3cb0a39f207e1cf1`,
  background.tsv `8cf9928cfefb64b7bd569a7f776f02f6de53bc971ea086bf2cbe311fbe85a6fd`, split.tsv `c298469e7d20f6fd4afc1d887f458e094794406e8bb1bdc2f457fb8905a2af55`,
  best_hits_train.json `d45f8610b0f308f6df11ff9d2f804f36d9305f80d1e8b2091ab19cf893e00aed`.
* MMseqs2 release 20-ae60e (`mmseqs-linux-avx2.tar.gz` sha256 `170e3e73e73449c43619ef9ee3de1401bc653df9ec3fe1761d00ee042846cc9d`); ESM-2 safetensors sha256 `a08adabb949fa67ad3c14b509d04fd60368b35007b0095e3358f81200c4f4db0`
  at revision `08e4846e537177426273712802403f7ba8261b6c` (matches the Hugging Face LFS record).

## Validation result and the rule frozen for the test (2026-12-01 12:15 UTC; `results/selected.json`, `results/validate.log`)
Criterion C (mean validation AUROC in the bands < 0.30 and 0.30-0.60): H 0.804, LR (C=0.01) 0.9838, RF 0.980, B(H,LR) (C=0.01, w=0.25) 0.9838, B(H,RF) (w=0.25) 0.980.
B(H,LR) is within 0.005 of LR, so the simpler candidate is chosen by the rule: **the learned arm alone, logistic regression on the ESM-2 embedding, C = 0.01.**
Thresholds from the validation negatives: flag at raw score 2.509 (99th percentile), unsure from -0.149 (95th percentile), out_of_domain above Mahalanobis distance 44.67.

## Looked at after the validation run, before the test (disclosed, validation data only)
The validation table showed a taxonomy-only baseline at AUROC 0.96-0.997 per band, as high as the learned arm: the matched sample is strongly separable by organism.
Diagnostics on validation (not used to change the frozen rule): positives against tier-1 negatives only (same taxon group and length bin): LR 0.968, RF 0.972, taxonomy 0.948;
macro-average AUROC inside the six taxon groups that have at least 10 positives and 10 negatives: LR 0.936, RF 0.948, composition forest 0.919, taxonomy 0.806, homology 0.791.
A logistic regression trained with sample weights that equalise the taxon-group composition of the two classes reaches 0.942 overall.
Because of this, the following are ADDED to the test report (post hoc, labelled as such): the within-group macro AUROC, the group-balanced logistic regression as an extra arm
(same C, fitted on the training set only), and out-of-domain / flag rates on three probe sets that no toxin was used to build
(uniform-random sequences, composition-preserving shuffles of non-toxins, synthetic heptad-repeat helical sequences that stand in for designed-like inputs).
None of them changes the rule, the thresholds or the test sets.

## Final test run (2026-12-01 12:21 UTC, `results/final_run.json`, `results/final.log`, `results/final_results.json`)
Run once, with `selected.json` (sha256 `41b2038d2d4887b5f10009b715277c80f8df941336f074629e1ec88eea66fd5c`), 2000 cluster-bootstrap resamples. A dry run of the same report code on VALIDATION rows (never the test sets) preceded it to find bugs.
Results are in MODEL_CARD_TOXIN.md. Two outcomes the protocol had anticipated were reported as found: the forest arm scored higher than the selected logistic arm on the time test (0.978 against 0.961; the rule is not changed), and the learned arm adds over homology only in the band below 0.30.

## Analyses added AFTER the final test (post hoc, same test data, no change to the rule or thresholds)
* paired AUROC differences of the selected arm against taxonomy-only, the composition forest and the forest arm (`results/extra_paired.json`);
* regrouping of the four bands into the service's three applicability bands (`results/service_bands.json`);
* flag rates by organism super-group (`results/by_super.json`);
* the ToxinPred 3.0 comparison on peptides of 10-35 residues and on the 36-200 residue part of the time test (`results/tp3_comparison.json`), which the protocol had listed as secondary.
