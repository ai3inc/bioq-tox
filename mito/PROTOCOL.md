# G2 pre-registered protocol (written 2026-12-02 BEFORE any held-out number was computed)

Workstream G2: own models for the toxicity endpoints that have no servable public model, trained on public-domain or openly licensed data and judged by novelty. This file is committed before the evaluation scripts are run; if a rule below changes after results exist, the change is listed in `docs/HANDOFF_g2.md` as a deviation with the reason.

## 1. Eligibility of an endpoint (checked on the curated table, before modelling)
* The data terms were read from the source itself and the verdict is USE or USE-WITH-ATTRIBUTION (`docs/g2_data_survey.md`).
* At least 300 labelled compounds after standardisation and de-duplication, and the minority class is at least 10% of them. Endpoints that fail this are reported "not built" with their counts.

## 2. Data preparation (identical for every endpoint)
* RDKit standardisation: parse, keep the largest organic fragment (must contain carbon), neutralise charges, drop stereochemistry, allowed elements H B C N O F Si P S Cl Br I Se, 3 to 100 heavy atoms; structures that fail are dropped and counted.
* De-duplication by the first block of the InChIKey (connectivity, no stereo). Conflicting labels of one compound are resolved by the endpoint's stated rule (in the table builder); a compound whose records tie is dropped and counted.

## 3. Models (nothing else is tried)
* Features: Morgan count fingerprint (radius 2, 2048 bits, folded) plus the RDKit 2D descriptor set (fixed list, clipped).
* Candidates per endpoint: L2 logistic regression (C in 0.01, 0.1, 1), LightGBM (fixed parameters), random forest (fixed parameters). The family is chosen by a 3-fold inner cross-validation (clusters kept together) on the TRAINING part only, by AUROC; the held-out part is never used for choosing.
* No Chemprop or other graph network was tried (not tried is not the same as "does not help"); stated in the model card.

## 4. Evaluation by novelty (never a pooled number alone)
* Clusters: Butina on 1 - Tanimoto of Morgan(2, 2048 bits), cutoff 0.4 (Tanimoto 0.6).
* Outer split: StratifiedGroupKFold, 5 folds over clusters, repeated with seeds 0, 1, 2 (15 held-out folds; every compound is held out once per repeat). Reported numbers are means over the three repeats of the AUROC computed on that repeat's pooled held-out predictions.
* Bands: for every held-out compound the maximum Tanimoto (Morgan 2, 2048 bits) to the training part of its own fold; bands < 0.4, 0.4-0.6, 0.6-0.8, >= 0.8. Per band and overall: n, positives, AUROC, AUPRC, MCC and balanced accuracy. MCC and balanced accuracy use the prevalence-matched threshold (the score above which the same share of compounds as the training prevalence is called positive), so no threshold is tuned on held-out labels.
* Trivial baselines, computed on the same folds: majority class (AUROC 0.5 by definition), nearest-neighbour Tanimoto contrast (max similarity to a training positive minus max similarity to a training negative), structural-alert count (RDKit FilterCatalog BRENK + NIH + PAINS counts, plus a short own list of textbook alerts for carcinogenicity and skin sensitisation; the sign of the rule is fixed on the training part), molecular-weight/logP-only (logistic regression on those two numbers), and physchem-12 (small gradient-boosted trees on 12 descriptors). "Best trivial baseline" = the one with the highest mean AUROC in the scope being compared.
* Intervals: cluster bootstrap (resampling clusters, 1000 draws, paired between model and baseline). 
* Calibration: Platt scaling fitted on the held-out scores of the other folds (cross-fitted), reliability table (10 equal-count bins) and Brier score next to the Brier score of the prevalence.
* Reference only (never a decision input): the same models on a random split, to show how much the pooled optimism is.
* Source split where a second independent source of the same endpoint exists (carcinogenicity: train CPDB, test ToxRefDB chronic neoplasia, after removing every test compound that is in the training set).

## 5. Decision rule (serve / not serve)
An endpoint is served only if ALL of:
1. R1: mean held-out AUROC of the selected model minus the mean AUROC of the best trivial baseline is at least 0.05 and the 95% cluster-bootstrap interval of that difference excludes zero (lower bound > 0).
2. R2: the AUROC in the band max-Tanimoto < 0.4 is at least 0.60. If it is lower, or the band has fewer than 20 positives or 20 negatives (not evaluable), the endpoint is served only with a hard applicability gate: a query whose maximum Tanimoto to the training set is below 0.4 gets call `out_of_domain` and no value.
3. R3 (only when the gate applies): inside the gate (bands >= 0.4 together) the model's AUROC is at least 0.65 and not below the best trivial baseline in that subset.
Tier is C for every served row (public data, no independent external set, no prospective test). Words such as "best", "SOTA" or rankings are not used.

## 6. Call thresholds (served rows)
Probabilities are the cross-fitted Platt-calibrated held-out scores. `flag` = probability at or above the point where at most 10% of the held-out known negatives are flagged; `clear` = probability at or below the 10th percentile of the held-out known positives (so at most 10% of known positives are called clear); between them `unsure`. If the two cut-offs cross, there is no `clear` band. The share of compounds that get a flag or clear call, the flag precision and the clear negative predictive value are reported per endpoint.

## 7. What a served row never contains
Free text from the model, guidance on changing a structure to move a score, residues or structures of other users. Requests are not logged.

## Addendum A (2026-12-02, written after the first full run of ten endpoint tables and BEFORE any run of the endpoints named here)
The first full run is recorded in `open/results/` (run 1 and an identical re-run). Nothing in sections 1-7 changed. Two things are added:
* Extra Tox21 cell-assay endpoints for the stress / signalling / epigenetic part of the gap (none of them is one of the 12 Tox21 challenge assays that the other workstream serves): caspase-3/7 activation in HepG2 (PubChem AID 1347034), HDAC inhibition (AID 1259388), endoplasmic-reticulum stress response (AID 1159519), hypoxia / HIF-1 (AID 1224894), AP-1 (AID 1159528), NF-kB (AID 1159518), Sonic-hedgehog pathway agonists (AID 1259390). Label = PubChem outcome Active against Inactive (any direction), majority over the samples of a compound, inconclusive dropped. Same eligibility, models, split, baselines, decision rule and thresholds.
* A sensitivity line is reported next to every decision (not a decision input): the same R1 test against the baselines named in the task brief only (nearest neighbour, structural alerts, molecular weight / logP), without the physchem-12 baseline that this protocol added. The binding decision stays the one of section 5.

## Addendum B (recorded after the fact, 2026-12-02)
Two further Tox21 tables, kidney-cell cytotoxicity (HEK293) and liver-cell cytotoxicity (HepG2), both from the CellTox Green assays at 24, 32 and 40 h (AIDs 1224875/1224881/1224871 and 1224878/1224883/1224879; positive = active at any of the three times, negative = inactive at every conclusive time, at least two), were added to the run together with the sensitivity output, after the first full run of ten tables and before any number for these two existed. They were not named in this file before they ran; addendum A, written afterwards, does not list them either. They fall under sections 1-7 unchanged. HEK293 turned out not eligible (minority 8.4%); HepG2 was modelled and not served.
