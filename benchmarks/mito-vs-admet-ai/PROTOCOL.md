> **Sanitised public copy.** This is the protocol that was frozen before any model was scored, with the amendment log. Rules, numbers, wording and the order of amendments are as in the original. Only these things were removed or replaced, and each place is marked in square brackets: local paths, pod and workspace names, internal file names, and example sequences taken from third-party data files. References to `code/`, `logs/`, `data/`, `results/` or `out/` point to the run folder, which is not published here.

The SHA-256 logged for the original file (sections 0 to 8 as frozen) was `65e1d0281eae0f521664764fb9d944c46b15c494288a003ff6fcaabada0ce2ee`. The sanitised copy below will not reproduce that hash, because of the two replacements above and this note.

---

# PROTOCOL: BioQ-Mito against ADMET-AI on Tox21 SR-MMP, with leak control

Written 2026-12-02 16:26 KST (07:26 UTC), BEFORE any model score was computed on any evaluation molecule. Compute: a disposable CPU-only pod, deleted at the end. [work directory and pod name removed]
Amendments are made only by appending a dated entry in section 12 and a line in `docs/AMENDMENTS.log`; nothing above section 12 is edited after the SHA-256 of this file has been logged (`logs/protocol_sha256.txt`).

The owner's question: is any ranking statement between BioQ-Mito and a published model possible? "We are behind" and "no clear difference" are acceptable outcomes. Nothing is tuned to look good.

## 0. What was already seen before this file was written (disclosure)

* Our own pool (PubChem AID 720637) was rebuilt in the pod with the unchanged table builder: 5,828 compounds, 884 hits (identical to the model card). TDC Tox21 SR-MMP was downloaded: 5,810 rows, 918 hits, split with TDC defaults into train 4,062 / valid 580 / test 1,162 (259 hits); TDC omitted 6 unparsable SMILES (aluminium hydrides) of the 5,810. These are counts of data, not model scores.
* From the BioQ-Mito model card (read first): its own held-out result (cluster split inside the Tox21 library) AUROC 0.928, physchem-12 baseline 0.861, nearest neighbour 0.829. From ADMET-AI's `admet.csv` (shipped in the package): SR-MMP size 5,804, AUROC 0.9247, AUPRC 0.698 on ADMET-AI's own random-split test. The latter was seen before this protocol. It is not a result of this benchmark, but it is not unseen either.
* From ADMET-AI's repository (`scripts/train_tdc_admet_all.py`, `docs/reproduce.md`) and the Chemprop 2 source: the released classification checkpoints are one multitask model per replicate, trained with `chemprop train ... --num-replicates 5` on the merged TDC classification table, default split RANDOM with sizes 0.8 / 0.1 / 0.1, a different split seed per replicate. No TDC scaffold test set is held out. This is the basis of the contamination verdict, which is verified in the report with data (section 5 below), not only quoted.

## 1. Test sets

**T1 (primary).** TDC `Tox21`, `label_name='SR-MMP'` (PyTDC), `get_split(method='scaffold', seed=42, frac=[0.7, 0.1, 0.2])`, key `test` (TDC's default seed is 42). Each test SMILES is standardised with the BioQ-Mito recipe (`stox_own.chem.standardise`: largest organic fragment, neutralised, stereo removed, elements H B C N O F Si P S Cl Br I Se, 3 to 100 heavy atoms). Test molecules are de-duplicated by the first block of the InChIKey (IK14) with majority label (ties dropped, counted).
* **Common set C1** = T1 molecules that BioQ-Mito can score (standardisation succeeds) AND for which ADMET-AI returns a value. All arms are scored on exactly C1; every headline number is on C1. The number excluded and the reason are reported, and ADMET-AI, physchem-12 and nearest neighbour are also reported on the full T1 as a secondary line.
* Labels: TDC `Y` (Tox21 Data Challenge labels).

**L (second test set, leak-free for both models, built only if defensible).** From our own provenance file (pool = PubChem AID 720637 compounds with a conclusive majority call, as in `DATA_PROVENANCE.md`):
1. Let U = union of the IK14 of every molecule in TDC `Tox21` under all 12 label names (everything ADMET-AI's Tox21 training data can contain; ToxCast is excluded by ADMET-AI's own download command).
2. L0 = pool compounds whose IK14 is not in U.
3. L = L0 without any compound whose maximum Tanimoto (Morgan radius 2, 2048 bits, the recipe's bit vector) to any molecule of U is >= 0.9.
4. Labels of L are the pool labels (majority of conclusive sample calls of AID 720637). They are not the TDC challenge labels; the label-definition mismatch is measured on P intersect TDC SR-MMP (agreement rate) and reported.
5. L is **reportable** only if it has >= 300 molecules, >= 30 hits and >= 30 non-hits. Below that it is described but no comparison is drawn from it ("underpowered").
6. Exploratory (not a decision input): L_strict = L without any compound that is also in any other TDC ADMET dataset ADMET-AI trains on, only if those tables can be downloaded in the time box. ADMET-AI trains multitask on all 12 TDC Tox21 columns, so a molecule that appears in Tox21 under any task is "seen" even when its SR-MMP cell is empty; U above already covers that.

## 2. Arms

| id | arm | training pool | notes |
|---|---|---|---|
| A | **BioQ-Mito, retrained with purge** | pool minus purge set (section 4) | the recipe unchanged: `select_family` (inner 3-fold on Butina-0.6 clusters) then `fit_family`, seed 0, all hyper-parameters as in `stox_own/evalkit.py` (code vendored, SHA-256 in `code/vendor_sha256.txt`). The family chosen by the recipe is reported; if it is not LightGBM the LightGBM fit is added as a sensitivity row only. Output = raw model probability (Platt scaling is monotone and cannot change AUROC/AUPRC). |
| B | **ADMET-AI** | n/a (released checkpoints) | `admet-ai` from PyPI (version recorded), default settings, column `SR-MMP`. Input on T1: the original TDC SMILES. Input on L: the pool's standardised SMILES. Sensitivity on T1 only: standardised SMILES. |
| C | physchem-12 (headline trivial baseline) | same pool as A | LightGBM on 12 descriptors, exactly `evalkit.baseline_scores` parameters. It is the strongest trivial baseline for this endpoint in the model card, so it is the pre-declared reference baseline. |
| D | nearest-neighbour contrast | same pool as A | max Tanimoto to a training hit minus max Tanimoto to a training non-hit (`evalkit`). |
| E | physchem + nearest neighbour | same pool as A | mean of the within-test-set ranks of C and D (labels are not used; ranks use test scores only). Reported next to C and D; the baseline named in the task as "physchem+nearest-neighbour". |
| F | NovoMCP | its own | only if its weights run (licence: MIT with attribution, from an earlier vetting note [file name removed]) and the tar.gz members pass a safe-load audit inside the pod, inside a 20-minute box. Contamination status "unknown" unless its README/NOTICE states its training data. |
| X | **leak control, not a result**: BioQ-Mito trained on the FULL pool (as served), scored on T1 | full pool | shown only to size the inflation a leak causes. Never in a comparison, never in a ranking sentence. |

## 3. Metrics and intervals

* Primary AUROC; secondary AUPRC (average precision, scikit-learn). Rank-based AUROC with average ranks for ties.
* **Paired bootstrap**: 2,000 resamples of the test molecules with replacement (n = size of the set), the SAME resampled indices for every arm, seed 20261202. Percentile 95% CI (2.5 and 97.5) for each arm's metric and for every pairwise difference (A minus B, A minus C, B minus C, ...). Point estimates are on the original (not resampled) set.
* Sensitivity (not a decision input): the same bootstrap resampling Murcko scaffold groups instead of molecules, because molecules of one scaffold are not independent.
* Diagnostic (not a decision input): A refit with LightGBM seeds 1 and 2 to show the spread caused by training randomness alone.

## 4. Purge rule (all-or-nothing)

Applies to the BioQ-Mito pool P (5,828 compounds, IK14 keyed).
1. Standardise every TDC SR-MMP test molecule (all 1,162 rows, both labels). Those that pass the recipe filter give IK14; those that do not (element or size) are fingerprinted with a loose standardiser (largest organic fragment, neutralised, no element or size filter) so that they are still matched on structure.
2. Remove from P every compound whose IK14 equals the IK14 of any test molecule. Report the count.
3. Count, then remove, every remaining P compound with maximum Tanimoto >= 0.9 (Morgan radius 2, 2048 bits) to any test molecule. Report counts at >= 0.9 (removed), and, after the purge, the residual numbers at >= 0.8 and >= 0.7 (not removed; shown so that the reader sees how close the nearest remaining neighbours are), plus the test-to-training maximum-Tanimoto distribution before and after.
4. A is trained on what remains. Nothing is partially kept: a molecule is either not a test molecule and not a near-duplicate of one, or it is out. Overlap counts are reported before (IK14, >= 0.9) and after (must be zero at IK14 and at >= 0.9; the script asserts it).
5. The TDC train and valid parts are NOT removed (ADMET-AI is trained on them too).
6. For L the purge is mirrored: A, C, D, E for L are trained on P2 = P minus L minus every P compound with Tanimoto >= 0.9 to an L member (zero overlap asserted at IK14 and 0.9).
7. The served model, the public repository, the site and every production app are not touched. This benchmark run is a separate fit in a disposable pod.

## 5. ADMET-AI contamination check (a section of the report)

Reported with data, not only quoted: (a) its training script and the Chemprop 2 split defaults (above); (b) `admet.csv` size 5,804 equals the 5,804 valid TDC SR-MMP rows; (c) overlap of T1 with the TDC SR-MMP train/valid/test parts (by construction T1 is a TDC part, so T1 is inside the data that the script merges); (d) an empirical memorisation probe: ADMET-AI AUROC on T1 against its AUROC on L (never seen), and on TDC train+valid (seen). The probe is read as evidence only, because the molecule populations differ.

## 6. What each result will mean (fixed now)

Let d = AUROC(A) - AUROC(B) with its paired 95% CI on the stated set. A **clear difference** needs the CI of d to exclude 0, |d| >= 0.02, and the AUPRC difference to have the same sign with its CI excluding 0. **Equivalent within 0.02** means the CI of d lies inside (-0.02, +0.02). Anything else is **inconclusive**. (0.02 is a convention for "large enough to matter", not a statistical threshold; it is chosen before the data.)

* T1 is contaminated in ADMET-AI's favour (section 5 will say so). Therefore: a clear difference in favour of A on T1 is conservative evidence (A is clean, B is inflated); an inconclusive result or a lead for B on T1 supports **no** statement either way.
* Also on T1, the training labels of A come from PubChem sample calls while the test labels are the challenge labels that B was trained on: this mismatch disfavours A. It is stated, not corrected.
* L is clean for both (if reportable). Only L can support a statement that B is ahead, or that the two are equivalent.
* **A rank or superiority statement for BioQ-Mito over ADMET-AI is called supportable only if BOTH hold:** a clear difference in favour of A on T1, and a clear difference in favour of A on L. A superiority statement for ADMET-AI needs a clear difference in favour of B on L. If L is not reportable, no rank statement is supportable (default).
* Against the trivial baselines (C, D, E): A "beats the baseline" on a set only under the clear-difference rule; otherwise it does not.
* Contamination verdict per arm and set is one of CLEAN (evidence of zero overlap, shown), CONTAMINATED (evidence of overlap, shown), UNKNOWN (no evidence either way; treated as contaminated).

## 7. Reporting

`REPORT.md` [in this release: the README of this folder] has: protocol summary; the overlap table before/after; the results table (AUROC and AUPRC with paired 95% CI, and differences); the contamination verdict for each arm and set; limits; and one plain sentence on whether a rank or superiority statement is supportable (default: no). Code and logs are kept in `code/` and `logs/`. Seeds: bootstrap 20261202; model seeds 0 (recipe) with 1 and 2 as diagnostics; TDC split seed 42.

## 8. Stopping rule

If a step is blocked for more than about 20 minutes (data unavailable, licence unclear, tool will not run) it is stopped and reported with the exact blocker. No substitute data or arm is improvised.

## 12. Amendments

**Amendment 1 (2026-12-02, after the purge report, before any model score).** L has 280 molecules (44 hits, 236 non-hits): below the 300-molecule threshold of section 1.5, so L is NOT reportable. Scores and intervals on L may still be computed and shown, labelled "descriptive only, underpowered"; they carry no weight in any section 6 rule and cannot support or contradict a rank statement. Measured data fact (no model involved): our pool labels and the TDC labels agree on 99.94% of the 5,370 compounds they share, so the label-mismatch sentence of section 6 is moot for T1. Nothing else changed. Logged in `docs/AMENDMENTS.log`.

**Amendment 2 (2026-12-02, erratum, wording only, after the scores).** Section 0 calls the ADMET-AI `admet.csv` AUROC 0.9247 a figure from "ADMET-AI's own random-split test". The file does not say how that figure was obtained; that description was an assumption and is withdrawn. No rule, set, arm or number in sections 1 to 8 depends on it. Logged in `docs/AMENDMENTS.log`.

---

## Amendments log (verbatim from the run's `docs/AMENDMENTS.log`; times are UTC)

```
2026-12-02T07:26:42Z PROTOCOL.md frozen (sha256 in logs/protocol_sha256.txt); header timestamp typo corrected (16:40 -> 16:26 KST) before freezing; no model score computed before this line
2026-12-02T07:28:47Z AMENDMENT 1 (clarification, before any model score): the purge report shows L = 280 molecules (44 hits, 236 non-hits), i.e. below the section 1.5 threshold of 300 molecules. Per section 1.5 L is NOT reportable. Interpretation fixed now: scores and CIs on L may be computed and shown for description, labelled "descriptive only, underpowered"; they carry no weight in any section 6 rule and cannot support or contradict a rank statement. Also noted: pool and TDC labels agree 99.94% on the 5,370 shared compounds (no label-definition mismatch to speak of), so the mismatch sentence in section 6 is moot for T1. Protocol text itself unchanged.
2026-12-02T07:42:50Z AMENDMENT 2 (erratum, wording only, after scores): protocol section 0 described admet.csv AUROC 0.9247 as ADMET-AI's own random-split test; the file does not say how it was obtained; assumption withdrawn; nothing in sections 1-8 depends on it.
```
