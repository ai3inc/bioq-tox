# BioQ-Mito model card (the package is `stox_own`)

Own small-molecule toxicity models trained on public data and judged by how new each test compound is. This card says what was tried, what passed a decision rule that was written before the held-out numbers were looked at, and what did not. Version 0.1.0, 2026-12-02. Tier of every row: **C** (public data, no independent external set, no prospective test).

**Result in one line.** Of 19 candidate endpoint tables, 10 had enough data to model and **1 passed the rule: mitochondrial membrane potential disruption (Tox21 HepG2 screen)**. Nine modelled endpoints did not beat the strongest trivial baseline by the required margin (four of them would have passed against the baselines named in the original brief only: see the sensitivity table), and nine tables were too small or too lopsided to model. Nothing was tuned after looking at held-out numbers; the protocol is [PROTOCOL.md](PROTOCOL.md).

## 1. How every number was made

* **Structures.** RDKit: largest organic fragment, neutralised, stereochemistry removed, elements H B C N O F Si P S Cl Br I Se, 3 to 100 heavy atoms; de-duplicated by the InChIKey connectivity block; conflicting labels resolved by majority, ties dropped (counts in `results/*.json`).
* **Features.** Morgan count fingerprint (radius 2, 2048 bits) plus the RDKit 2D descriptors (`Ipc` removed).
* **Models.** L2 logistic regression (C 0.01, 0.1, 1), LightGBM (200 trees, fixed settings), random forest (150 trees, fixed settings); the family is chosen by a 3-fold inner cross-validation inside the training part only. No graph network (Chemprop or similar) was tried; "not tried" is not "does not help".
* **Split.** Butina clusters at Tanimoto 0.6, 5-fold grouped cross-validation, three seeds (15 held-out folds; every compound is held out once per seed). Held-out compounds are banded by their maximum Tanimoto to the training part of their own fold (< 0.4, 0.4-0.6, 0.6-0.8, >= 0.8). With 0.6 clusters held out, most compounds fall in the first two bands; the two upper bands are small and noisy.
* **Baselines on the same folds.** Majority class (AUROC 0.5), nearest-neighbour Tanimoto contrast, structural-alert count (RDKit BRENK + NIH + PAINS, plus a short own list of textbook alerts for carcinogenicity), molecular weight and logP only (logistic regression), and **physchem-12** (small gradient-boosted trees on 12 descriptors). Physchem-12 is stricter than the brief's list; it is part of the pre-registered protocol and it is what blocked four endpoints. The brief-only comparison is in section 3.
* **Intervals.** Cluster bootstrap, 1,000 draws, paired between model and baseline.
* **Calibration.** Cross-fitted Platt scaling on held-out scores; Brier score next to the Brier score of the base rate alone.
* **Reference only.** A random 5-fold split of the same family, to size how much a pooled random split flatters the model.
* **Decision rule (written before the held-out numbers).** Serve only if (R1) held-out AUROC beats the strongest trivial baseline by at least 0.05 with a 95% interval of the difference that excludes zero, and (R2) the AUROC in the band < 0.4 is at least 0.60; otherwise only behind a hard gate `max_tanimoto >= 0.4` that also needs inside-gate AUROC >= 0.65 (R3). Eligibility: at least 300 compounds and a minority class of at least 10%.

## 2. Overview

| endpoint | compounds | positives | model chosen (folds) | held-out AUROC [95% CI] | strongest trivial baseline (AUROC) | difference [95% CI] | R1 | AUROC band < 0.4 | decision |
|---|---|---|---|---|---|---|---|---|---|
| ap1_signalling | 6409 | 503 (7.8% minority) | - | - | - | - | - | - | **not built** (needs >= 300 compounds and >= 10% minority) |
| carcinogenicity_cpdb | 1086 | 952 (88%) | lr_0.01 10, rf 5 | 0.636 [0.591 to 0.676] | nn (0.649) | -0.013 [-0.050 to 0.027] | no | 0.619 | **not served** |
| casp3_hepg2 | 6753 | 286 (4.2% minority) | - | - | - | - | - | - | **not built** (needs >= 300 compounds and >= 10% minority) |
| cytotox_hek293 | 6589 | 551 (8.4% minority) | - | - | - | - | - | - | **not built** (needs >= 300 compounds and >= 10% minority) |
| cytotox_hepg2 | 6502 | 693 (11%) | lgbm 12, rf 3 | 0.840 [0.822 to 0.856] | physchem12 (0.802) | +0.038 [0.023 to 0.052] | no | 0.816 | **not served** |
| dev_fetal | 535 | 144 (27%) | lr_0.1 6, rf 3, lgbm 3, lr_1 2, lr_0.01 1 | 0.622 [0.573 to 0.672] | nn (0.650) | -0.029 [-0.080 to 0.026] | no | 0.602 | **not served** |
| dna_damage_cell | 5219 | 420 (8.0% minority) | - | - | - | - | - | - | **not built** (needs >= 300 compounds and >= 10% minority) |
| er_stress_response | 6174 | 57 (0.9% minority) | - | - | - | - | - | - | **not built** (needs >= 300 compounds and >= 10% minority) |
| haematology | 726 | 285 (39%) | lr_0.01 14, rf 1 | 0.686 [0.650 to 0.724] | physchem12 (0.646) | +0.040 [0.007 to 0.074] | no | 0.662 | **not served** |
| hdac_inhibition | 6831 | 306 (4.5% minority) | - | - | - | - | - | - | **not built** (needs >= 300 compounds and >= 10% minority) |
| hif1_hypoxia | 6606 | 31 (0.5% minority) | - | - | - | - | - | - | **not built** (needs >= 300 compounds and >= 10% minority) |
| kidney | 730 | 296 (41%) | rf 12, lr_0.01 2, lgbm 1 | 0.647 [0.610 to 0.680] | physchem12 (0.652) | -0.005 [-0.033 to 0.022] | no | 0.666 | **not served** |
| mito_membrane_potential | 5828 | 884 (15%) | lgbm 15 | 0.928 [0.918 to 0.936] | physchem12 (0.861) | +0.067 [0.055 to 0.079] | yes | 0.893 | **served** |
| nervous_system | 667 | 118 (18%) | lgbm 8, rf 7 | 0.657 [0.609 to 0.704] | nn (0.634) | +0.023 [-0.028 to 0.072] | no | 0.654 | **not served** |
| nfkb_signalling | 6443 | 13 (0.2% minority) | - | - | - | - | - | - | **not built** (needs >= 300 compounds and >= 10% minority) |
| repro_performance | 686 | 235 (34%) | rf 14, lr_0.01 1 | 0.686 [0.644 to 0.727] | physchem12 (0.646) | +0.041 [0.000 to 0.079] | no | 0.653 | **not served** |
| shh_pathway | 6698 | 39 (0.6% minority) | - | - | - | - | - | - | **not built** (needs >= 300 compounds and >= 10% minority) |
| thyroid_axis_in_vitro | 6648 | 747 (11%) | lgbm 11, rf 4 | 0.835 [0.818 to 0.849] | physchem12 (0.806) | +0.029 [0.018 to 0.040] | no | 0.786 | **not served** |
| thyroid_in_vivo | 665 | 133 (20%) | lr_0.01 9, rf 3, lgbm 3 | 0.608 [0.561 to 0.651] | physchem12 (0.624) | -0.016 [-0.062 to 0.027] | no | 0.592 | **not served** |

## 3. Sensitivity (not a decision input)

The same R1 test against the baselines named in the original brief only (nearest neighbour, alerts, molecular weight / logP), without physchem-12:

| endpoint | protocol decision (strongest baseline incl. physchem-12) | difference vs the baselines named in the brief only | brief-literal R1 | status if only the brief's baselines counted |
|---|---|---|---|---|
| carcinogenicity_cpdb | not served | -0.013 [-0.050 to 0.027] vs nn | no | not served |
| cytotox_hepg2 | not served | +0.079 [0.059 to 0.097] vs mw_logp | yes | served |
| dev_fetal | not served | -0.029 [-0.080 to 0.026] vs nn | no | not served |
| haematology | not served | +0.065 [0.022 to 0.107] vs nn | yes | served |
| kidney | not served | +0.039 [-0.000 to 0.078] vs mw_logp | no | not served |
| mito_membrane_potential | served | +0.099 [0.086 to 0.113] vs nn | yes | served |
| nervous_system | not served | +0.023 [-0.028 to 0.072] vs nn | no | not served |
| repro_performance | not served | +0.053 [0.016 to 0.092] vs nn | yes | served |
| thyroid_axis_in_vitro | not served | +0.055 [0.039 to 0.071] vs mw_logp | yes | served |
| thyroid_in_vivo | not served | +0.006 [-0.046 to 0.067] vs mw_logp | no | not served |

Four endpoints (liver-cell cytotoxicity, haematology findings, reproductive-performance findings, thyroid-axis in vitro) pass that weaker comparison and fail the pre-registered one. They are **not served**. Their held-out AUROCs are 0.84, 0.69, 0.69 and 0.83 (section 2); the margin over a 12-descriptor model is 0.03 to 0.04. If the owner wants them live as research-grade rows, the weights can be exported with `scripts/run_endpoint.py --export-anyway` and the page must say they did not pass the rule.

## 4. The served row: mitochondrial membrane potential disruption (Tox21 HepG2 screen)

**What it is.** LightGBM (200 trees) on Morgan counts and RDKit descriptors, fitted on 5,828 compounds (884 hits) from the Tox21 qHTS mitochondrial membrane potential screen in HepG2 cells (PubChem AID 720637; label = Active in either direction, inconclusive dropped, majority over a compound's samples). Output: a calibrated probability of a screening hit, and a call (`flag` at p >= 0.220, `clear` at p <= 0.106, `unsure` between; at most 10% of known non-hits are flagged and at most 10% of known hits are called clear on held-out compounds). The calibration is to the screen's own base rate (15%).

**Why it passes.** A 12-descriptor model already reaches AUROC 0.86 (physical properties carry much of the signal); the fingerprint model adds a margin of 0.07 that holds in every similarity band.

#### mito_membrane_potential: held-out AUROC by novelty band (max Tanimoto of the compound to its training part), mean of 3 repeats

| band | compounds (positives) | model | nn | alerts_generic | mw_logp | physchem12 |
|---|---|---|---|---|---|---|
| all | 5828 (884) | 0.928 | 0.829 | 0.537 | 0.767 | 0.861 |
| <0.4 | 1333 (205) | 0.893 | 0.761 | 0.512 | 0.802 | 0.832 |
| 0.4-0.6 | 3721 (586) | 0.933 | 0.841 | 0.552 | 0.774 | 0.870 |
| 0.6-0.8 | 712 (83) | 0.950 | 0.847 | 0.533 | 0.684 | 0.863 |
| >=0.8 | 61 (11) | 0.995 | 0.986 | 0.463 | 0.718 | 0.876 |

Model in detail (prevalence-matched threshold for MCC / balanced accuracy):

| band | AUROC | 95% CI | AUPRC | MCC | balanced accuracy |
|---|---|---|---|---|---|
| all | 0.928 | 0.918 to 0.936 | 0.746 | 0.638 | 0.819 |
| <0.4 | 0.893 | 0.870 to 0.913 | 0.625 | 0.535 | 0.766 |
| 0.4-0.6 | 0.933 | 0.922 to 0.943 | 0.771 | 0.656 | 0.823 |
| 0.6-0.8 | 0.950 | 0.925 to 0.969 | 0.779 | 0.653 | 0.866 |
| >=0.8 | 0.995 | 0.968 to 1.000 | 0.976 | 0.833 | 0.903 |

Calibration (cross-fitted Platt): Brier 0.067 against 0.129 for the base rate alone. Random-split reference AUROC (same family): 0.933.
Calls: flag at p >= 0.220 (share of compounds 0.207, precision 0.590 against a base rate of 0.152); clear at p <= 0.106 (share 0.701, negative predictive value 0.978).


**What it does not cover.** Animals or people (the label is a cell-assay hit). Direction and potency (agonist-like and antagonist-like hits are both positives; no concentration). Mechanism (compounds that kill cells, and fluorescent or otherwise interfering compounds, are hits as well; a flag is not proof of a mitochondrial mechanism). Other cell types, longer exposures, metabolism (no liver enzymes in the assay). Metals, organometallics, salts, peptides, very large structures. A `clear` call means "no screening hit expected", not "safe".

**Overlap.** The 12 Tox21 challenge assays include a mitochondrial membrane potential head (SR-MMP), for which the December 2026 survey lists public models (ADMET-AI, NovoMCP). Another workstream may serve one. This row's own evaluation used held-out compound clusters. On 2026-12-02 it was also compared with ADMET-AI on the TDC SR-MMP test set, after removing every test molecule from our training: AUROC 0.906 against 0.952. ADMET-AI's training script covers the whole TDC set, so that comparison is not clean; the same leak gives this model 0.993. On a small leak-free set (280 molecules, below the floor we had set) it was 0.888 against 0.870, difference +0.018 (-0.018 to +0.059): inconclusive. NovoMCP's SR-MMP head scored at chance (AUROC 0.51) and was not usable. Protocol and numbers: [`../benchmarks/mito-vs-admet-ai/`](../benchmarks/mito-vs-admet-ai/README.md). No rank claim.

## 5. What was not served, in plain words

* **Developmental toxicity (ToxRefDB fetal findings at <= 100 mg/kg/day), kidney findings, thyroid-gland findings (in vivo), carcinogenicity (CPDB):** the model is no better than a nearest-neighbour or a 12-descriptor baseline (differences -0.03 to -0.005, intervals include zero). **Nervous-system findings:** +0.02 over nearest neighbour, interval includes zero. In the CPDB the carcinogenicity source split (train CPDB, test ToxRefDB chronic neoplasia on 321 compounds not in training) gave AUROC 0.557, i.e. almost nothing.
* **Not built, too lopsided:** DNA-damage response in cells (8.0% hits), kidney-cell cytotoxicity (8.4%), caspase-3/7 (4.2%), HDAC (4.5%), AP-1 (7.8%), ER stress, hypoxia, NF-kB, Sonic-hedgehog (all under 1%), phospholipidosis (37 curve-confirmed activators of 3,509 compounds).
* **Not built, no usable data:** skin sensitisation (195 LLNA or 276 human chemicals, below 300), skin irritation, eye irritation (no retrievable licence-clear table), nephro-/neuro-/haematotoxicity in humans.
* The ToxRefDB labels are animal study findings at a dose cut (<= 100 mg/kg/day, rat/mouse/dog/rabbit, mostly pesticides, about 880 chemicals); they are not human organ toxicity, and a model trained on them would cover pesticide-like chemistry only.

## 6. Limits that apply to everything here

* Public data, our own model, no independent external set and no prospective test: tier C. The one source split we could run (carcinogenicity) did not hold.
* The held-out numbers are for compounds at least a Butina-0.6 cluster away from training; they are optimistic for compounds from a genuinely new chemical series. The measured random-split AUROC is shown next to each decision.
* In vitro Tox21 hits include cytotoxic and assay-interfering compounds; a model learns them too.
* The model files record the RDKit version they were built with; the service refuses to load them with another one.
* Dual use: the output is a screening probability. It contains no guidance on changing a structure to move a score and none is intended.

## 7. Files

`stox_own/` (chemistry, inference, evaluation kit), `scripts/` (table builder, endpoint runner, results writer), `data/tables/` (label tables of the licence-clear sources), `results/` (per-endpoint JSON and held-out scores), `RESULTS.md` (all tables), `PROTOCOL.md`, `DATA_PROVENANCE.md`, `NOTICE`.
