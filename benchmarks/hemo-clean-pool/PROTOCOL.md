> **Sanitised public copy.** This is the protocol that was frozen before any model was scored, with the amendment log. Rules, numbers, wording and the order of amendments are as in the original. Only these things were removed or replaced, and each place is marked in square brackets: local paths, pod and workspace names, internal file names, the size and per-source composition of the BioQ service's training pool (the public repository already states that the pool includes sources with unclear terms), and example sequences taken from third-party data files. References to `code/`, `logs/`, `data/`, `results/` or `out/` point to the run folder, which is not published here.

---

# PROTOCOL: a licence-clean BioQ-Hemo against the served recipe, same protocol for every arm

Written 2026-12-02 18:24 KST (file modification time; see AMENDMENTS.log A1), BEFORE any model was fitted or scored on any peptide. Pool
and label counts (not scores) had already been computed by `code/prep.py` and are quoted below as facts; no AUROC, AUPRC
or any difference of them exists yet. Changes only as dated entries in `AMENDMENTS.log`.

Question (owner): can the served BioQ-Hemo be retrained on data whose terms are clear (class A) without losing
performance that matters? A negative answer ("do not replace") is an acceptable outcome. Nothing is deployed,
swapped, uploaded or published by this work.

## 1. What is measured

Task: score a peptide (5-200 aa standard residues) for hemolysis. Label = model-card definition: hemolytic (1) when the
median HC50 against HUMAN erythrocytes is <= 100 uM, else 0 (`biotox/data_dbaasp.py`, 50%-lysis rows only, uM, median).
Secondary: the experimental human-cell cytotoxicity head (section 7).

Everything uses the public `biotox` package (read-only copy shipped to the pod) and
`eval.clusters`, `eval.bands`, `eval.stats`: this is the model card's protocol and the recipe the card states is the
service's ("Same architecture and hyper-parameters as section 1"): logistic regression on 26 composition features
(C=0.1, balanced) + five forests x 500 trees (min_samples_leaf 3, balanced, seeds 20261127, 11, 23, 37, 41) on ESM-2
650M layer-33 mean embeddings (pinned revision `08e4846e...`, start/end tokens excluded, fp32 on CPU) + blend 0.2 / 0.8
through 999-knot quantile grids of a label-free reference population. Every arm is trained with `biotox.train.train`; only
the training rows differ.

## 2. Evaluation rows (the SAME for every arm)

EVAL = the DBAASP human-erythrocyte 50%-lysis table of the model card: 2,035 peptides, 694 hemolytic (reproduced by
`prep.py` from the 2026-11-27 harvest, sha256 of the table equals the released one `80961f06...`).
Clusters: single linkage at identity 0.60 (`eval.bands.identity`, `eval.clusters.components`) over EVAL, as in the card.
Folds: `eval.clusters.assign_folds(cluster_id, 5, seed)`: whole clusters to five folds. Seeds: 20261201 (the card's seed),
20261202, 20261203. Every EVAL peptide is scored out-of-fold exactly once per seed, by a model trained without that
fold's clusters. (Interpretation, stated because the card names one seed: "all three seeds" = these three fold seeds. The
card's own layout, 20% held-out clusters + five folds on the rest, is not repeated; grouped five-fold over all 2,035 rows
uses the same code and gives every peptide a score.)

Purge (applied to EVERY arm, identical rule): for each fold, a training row is removed if it is (a) a held-out peptide, or
(b) a near-duplicate (>= 90% identity) of ANY held-out peptide of that fold, where near-duplicate = card identity
(`eval.bands.identity`) >= 0.90 OR the alignment rule of the earlier hemolysis benchmark (global alignment identity
over the longer sequence >= 0.90 with match +1 / mismatch -1 / gap open -2 / extend -1, OR best local alignment identity over the
shorter >= 0.90 with the shorter >= 8 residues, OR the shorter (>= 8) is a contiguous substring of the longer). A pool with
more rows never sees the fold's clusters or their near-duplicates. Pairs are searched with a 5-mer index that is lossless
for this rule.

Identity bands (card): per held-out peptide, the best card identity to the TRAINING rows. To keep the held-out set
identical for all arms, the band is computed against the UNION of S's and C2's training rows after the fold's purge
(C1 is a subset of C2). Bands: new < 0.60, related 0.60-0.99, in training >= 0.99. The "< 0.6 band" of the decision rule is
"new" in this sense: peptides that are new to every arm. As a sensitivity (descriptive only) the band against C1's own
rows is also reported.

## 3. Arms

| arm | training rows (before the per-fold purge) | row source / class |
|---|---|---|
| S | a recorded version of the service pool ([number of groups and internal file names removed]; 0.90-identity groups, pooled median label <= 100 uM, weight min(n,4)), labels and weights as stored | mixed; see section 8 |
| C1 | the EVAL table rows themselves (2,035; weight min(n,4)), i.e. exactly the rows and rule of the released model | DBAASP, class A |
| C2 | C1 + DBAASP rows read as censored bounds (section 4): 2,381 new peptides (192 hemolytic) | DBAASP, class A |
| reference | the released DBAASP-only model = recipe and data of C1; C1's out-of-fold refit stands in for it (released weights cannot be scored out-of-fold: they were fitted on all EVAL rows). Fidelity check: C1 fitted on all EVAL rows against the released weights (section 9) | - |

DRAMP 5.0 was not used: the DRAMP downloads page serves only the DRAMP 3.0 files (`DRAMP3.0_new/...`; guessed 5.0 paths
return 404), so v5 could not be retrieved quickly. DRAMP 3.0 is not substituted (the instruction named 5.0; the
earlier survey measured about 100 new sequences from it, most without a concentration).

Label-free reference population for every arm's grids and flag cut: 2,000 valid DBAASP sequences drawn with seed 20261202
from those that are in none of EVAL, S's pool, or C2's censored rows (4,248 candidates, `ref0.txt`). It has no label; it is
the same for every arm and fold, and disjoint from every arm's training rows.

## 4. Label rule for the extra DBAASP rows (C2), fixed now

Human-erythrocyte measurements, standard 5-120 residue peptides, units converted exactly as the card does (uM, nM, mM;
ug/ml with the peptide mass; any other unit dropped). A row states "x% hemolysis at concentration c", with an optional
inequality on x. Each row casts a vote on which side of 100 uM the HC50 lies, assuming a monotone dose response:
- R2: x > 55 (no inequality) and c <= 100 uM -> hemolytic (HC50 < c <= 100)
- R3: x < 45 (no inequality) and c >= 100 uM -> not hemolytic (HC50 > c >= 100)
- R4: "> x" with x >= 50 and c <= 100 uM -> hemolytic
- R5: "< x" with x <= 50 and c >= 100 uM -> not hemolytic
- rows with 45 <= x <= 55 and no inequality are the card's exact 50% rows (they define EVAL, not C2)
- every other row is ambiguous and casts no vote (e.g. "70% lysis at 400 uM", "10% lysis at 50 uM").
Per peptide: label by majority of votes, a tie is dropped (conflict), weight min(votes, 4). Peptides already in the EVAL
table keep their exact-rule label and are never re-labelled. Counts per rule and per outcome are in `results/` (from
`prep_counts.json`): 2,383 peptides carry votes and are not in EVAL, 2 tie and are dropped, 2,381 are used (192 hemolytic).
(The earlier survey counted 2,383 / 194 because it resolved ties to hemolytic.)

## 5. Metrics and statistics (fixed now)

Primary: AUROC of the blend score (hemolytic = positive; ties by average rank, `eval.bands.auroc`). Secondary: AUPRC
(`eval.stats.average_precision`). Per seed the OOF scores of all 2,035 peptides give one value; the reported value is the
mean over the three seeds. Interval: cluster bootstrap over EVAL's 0.60-clusters, 2,000 resamples, seed 20261201, the SAME
resample used for every arm and every seed (clusters do not depend on the fold seed); inside each resample the three
per-seed AUROCs (restricted to that seed's band mask where a band is analysed) are averaged. PAIRED differences are formed
inside each resample: C1 - S, C2 - S, C2 - C1. 95% interval = 2.5th/97.5th percentile of the resampled differences.
Overall and in the "new (< 0.6)" band. No multiplicity adjustment.

Viability of the band analysis (fixed): the "new" band needs, in every seed, at least 100 peptides with at least 25 of each
class; otherwise the band condition of the decision rule cannot be evaluated and the verdict cannot be "acceptable".

## 6. Decision rule (fixed now)

Let D = AUROC(C) - AUROC(S), C in {C1, C2}, with the paired 95% interval of section 5.
- **acceptable to replace the served model**: lower bound of D overall >= -0.03 AND lower bound of D in the new (< 0.6)
  band >= -0.05 (both bands viable);
- **better**: acceptable AND lower bound of D overall > 0;
- otherwise **do not replace**.
Stated for C1 and for C2 separately. If both pass, the choice between them is made on C2 - C1 only when its interval
excludes 0; otherwise C1 (fewer assumptions) is the default candidate. AUPRC is reported but is not part of the rule.

## 7. Cytotoxicity head (same design, descriptive decision)

The served cytotoxicity head (ESM-2 650M mean vector -> standardised -> logistic C=0.1 balanced,
no weights) was fitted on a 632-row "wider cell" [internal script name removed]. Reading the code: its
rows are DBAASP human nucleated-cell measurements of ANY stated effect level (median <= 100 uM); Hemolytik 2 and HemoPI 2
sequences are used only to REMOVE DBAASP rows (identity < 0.40 purge). No non-DBAASP row enters it. Arms (all logistic heads
as served, `biotox.train.train_cytotoxicity` recipe, rank score = decision function, no grid or flag):
Cy-S = the served cell rule on all DBAASP rows (1,948 peptides; without the 0.40 purge, which only removes rows);
Cy-C1 = the card's 50%-effect rule (1,485 peptides = released head's rows); Cy-C2 = Cy-C1 + censored cytotoxicity rows
(437 peptides, 40 positive; explicit "cytotoxicity / cell death / killing" wording only, same R2-R5 rules).
EVAL-cyto = the 1,485-row card table (labels by the card rule), clusters 0.60, same seeds, same purge and bands, same
bootstrap; the section 6 numbers are applied for information. Because Cy-S rows are already class A, a replacement is not
needed for licence reasons.

## 8. Pool composition and sources (reported, not decided)

Per-row source tags are NOT stored in the service pool ([internal pool file name removed] holds only sequence, label, weight; each group's label
is a pooled median across sources). What can be recovered is exact-sequence membership of each pool row in each source
file: a tagged pool table [file name removed] (DBAASP table, DBAASP censored, DBAASP other record, Hemolytik 2, HemoPI 2
cross-validation, TIGER). Reported per arm: rows by membership combination and licence class [that table is not published; per-source row counts of the pool are withheld]. A pool row whose sequence is in
a class A source AND in a class C/U source cannot be assigned to one; those are counted as "A + non-A". The label of a pool
row may be pooled from either.

## 9. Final fit and bundle (after the verdict, same code path)

Fit C1 and C2 on their whole pools with `biotox.train.train` (reference = every valid DBAASP sequence that is not a training
row of that arm, as the released model did), export in the service's artifact layout [internal artifact names removed] and the public `biotox` model directory, with SHA256SUMS and a data manifest. Checks: the
service loader's array names, dtypes and shapes; reload through `biotox` reproduces in-memory scores; C1 fitted on all EVAL
rows against the released weights (Spearman on shared sequences). Nothing is uploaded.

## 10. What cannot be controlled (stated before the run)

- S is the service RECIPE on the recorded service pool, not the served weights (those are not scorable out-of-fold: 82%
  of EVAL is in their training pool). The served composition head sits on an older pool [size removed] with pre-fix DBAASP labels
  and is not reproducible row by row; here S's composition arm is refit on the recorded pool version. The served grids come from a different reference population
  and cut [internal name and value removed]; this protocol uses ref0 and the recipe's 0.1963 flag rate (flags are not evaluated anyway).
- S's training labels for EVAL peptides outside the held-out fold are the pool's pooled labels, not the EVAL labels.
- EVAL labels, clusters and C1/C2's labels all come from one database (DBAASP) and one rule. Cross-source label agreement is
  82-89% (an earlier internal survey), a ceiling on every number here. DBAASP-measured held-out peptides favour arms trained on
  DBAASP rows over arms trained on other labellers' rows; S is hurt by this and C1/C2 helped, which this design cannot
  separate from a true gain. (An evaluation on peptides outside DBAASP does not exist in a licence-clean form.)
- Identity is the card's contiguous-block lower bound for clusters and bands; near-duplicates are purged by both that and the
  stricter alignment rule. Remote homologs remain.
- ESM-2 pre-training data (UniRef50) can contain any peptide; equal for all arms.

---

## Amendments log (verbatim from the run's `AMENDMENTS.log`; times are KST)

```
# Amendments to docs/PROTOCOL.md (dated, KST; each says whether any score existed when it was made)
2026-12-02 18:24  A0  Protocol written. Counts from code/prep.py were known (pool composition, censored rows 2,381 / 192, EVAL tables reproduced
                      sha256-exact, ref0 2,000 sequences); no AUROC/AUPRC or model score existed.  Scores existed: NO
2026-12-02 18:26  A1  Timestamp correction: A0 and the PROTOCOL header first said 18:27 (an estimate later than the clock); the file was written at 18:24 (mtime).
                      Nothing else changed.  Scores existed: NO
2026-12-02 18:34  A2  CV runs started (code/cv.py: hemo and cyto, seeds 20261201-3). No protocol rule changed. Scores existed when written: NO (the run had just been launched)
2026-12-02 18:35  A3  Implementation fix, no rule change: 11 rows of the recorded service pool are shorter than 5 residues (example not reproduced), outside the 5-200 aa range that
                      the recipe trains on and scores (biotox.features.valid_sequence); they were never embedded and the first hemolysis fit crashed (KeyError). cv.py now drops
                      rows that are not valid_sequence from every arm's training rows (affects S only: 11 rows [pool size removed]). The hemolysis run was restarted.  Scores existed: NO
2026-12-02 18:35  A4  Timestamp correction: A2 and A3 first carried estimated times (18:35, 18:38) later than the clock; they are now 18:34 and 18:35 (from `date`). From here times come from `date`.
2026-12-02 18:47  A5  Compute amendment, made before any score was seen (only fit timings were seen): the first full-recipe fits took 146-308 s each on the 4-core pod under contention, i.e. 15 hemolysis folds x 3 arms
                      would need more than the time budget. In the hemolysis cross-validation EVERY arm (S, C1, C2) now uses ONE forest of 500 trees (seed 20261127, the first of the five recipe seeds) instead of the
                      recipe's five forests; all other settings, the purge, the bands, the seeds and the rule are unchanged. The final bundles (section 9) are fitted with the full five forests. The cytotoxicity head
                      has no forest and is unchanged (its three-seed CV had already finished before this change; no score was looked at). Consequence stated in the report: the CV numbers are for a 500-tree
                      version of the recipe; the effect of five forests (small, equal for all arms in principle) was not measured here unless a confirmation run is listed in the results.  Scores existed: NO
2026-12-02 18:55  A6  The compute estimate behind A5 was wrong: the slow timings came from CPU contention (the cytotoxicity run, the embedding job and the CV shared four cores); uncontended, one 500-tree forest takes about 6 s,
                      i.e. the full five-forest recipe needs roughly 18 minutes for the whole hemolysis CV. The 500-tree hemolysis run (A5) finished first (3 seeds, scores saved as oof_hemo_*, NOT analysed, no hemolysis
                      score looked at). The FULL five-forest recipe is now run for all three seeds (oof_hemo5_*) and is the PRIMARY analysis, as section 1 of the protocol says; the 500-tree run is analysed afterwards as a
                      sensitivity (effect of ensemble size). Which run is primary was fixed here, before any hemolysis score was seen. Decision rule, arms, purge, seeds: unchanged.  Scores existed (hemolysis): saved, none looked at
2026-12-02 19:03  A7  Disclosure, no rule change: the 500-tree SENSITIVITY run (oof_hemo_*, file tag 'hemo') was analysed (code/analyze.py hemo, results_hemo.*) while the PRIMARY five-forest run (oof_hemo5_*) was still running, and its scores were
                      read before the primary scores existed. Which run is primary was fixed in A6 before any hemolysis score was seen; nothing (arms, rule, thresholds, band definition, seeds) was changed after reading it. The primary
                      run is analysed with the same code; if the two runs disagree on a verdict the report says so and the primary one governs.  Scores existed: YES (sensitivity run only)
2026-12-02 19:04  A8  Exploratory add-on, defined before the primary run was analysed and NOT part of the decision rule: code/label_source_check.py re-scores the SAME out-of-fold scores against a second label source (TIGER human-RBC HC50
                      labels for the held-out EVAL peptides that TIGER also lists), to see whether the S / C1 / C2 ordering depends on who labelled the peptides. Paired cluster bootstrap as in section 5.  Scores existed: YES (500-tree run only)
2026-12-02 19:23  A9  Run complete, no rule changed: primary (five-forest, oof_hemo5_*) analysed with code/analyze.py hemo <dir> hemo5; verdicts C1 better, C2 acceptable to replace; the 500-tree sensitivity gives the same verdicts; exploratory TIGER-label
                      check (A8) run on the primary scores (C1 - S -0.001, C2 - S -0.025). The pod was deleted. [housekeeping note about the report file removed]
```
