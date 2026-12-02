> **Sanitised public copy.** This is the protocol that was frozen before any model was scored, with the amendment log. Rules, numbers, wording and the order of amendments are as in the original. Only these things were removed or replaced, and each place is marked in square brackets: local paths, pod and workspace names, internal file names, the size and per-source composition of the BioQ service's training pool (the public repository already states that the pool includes sources with unclear terms), and example sequences taken from third-party data files. References to `code/`, `logs/`, `data/`, `results/` or `out/` point to the run folder, which is not published here.

---

# PROTOCOL: BioQ-Hemo against published hemolysis predictors, with leak control

Written 2026-12-02 16:19 KST (first write; file last edited 16:20, see Amendments 1 and 3), before any model was scored on any test peptide and before any evaluation number
(AUROC, AUPRC, or any difference of them) was computed. Sequence-overlap counts (how many candidate peptides survive a purge)
are not evaluation numbers; they may be computed before scoring and are logged. Changes only through the dated amendment log at the end.

Owner's question: can any ranking statement between BioQ-Hemo and published hemolysis predictors be made honestly?
"We are behind" and "no clear difference" are acceptable outcomes. Nothing is tuned: every model is used as published or as served.

## 1. What is being measured

Task: classify a peptide (6-39 standard residues) as hemolytic or not for mammalian red blood cells, sequence only.

**Label definition (model-card definition, used for every test peptide whose source gives a number).**
Positive (1) = median HC50 against human erythrocytes <= 100 uM (the 50% lysis concentration, converted to uM).
Negative (0) = a measured HC50 > 100 uM (a source that states "no lysis up to X uM" with X >= 100 counts as 0, as in the source's own HC50 column).
A stated inequality that does not decide the side of 100 uM is dropped. Replicates: median.
This is the rule of `biotox/data_dbaasp.py` and of the served model's pool (HC50 <= 100 uM).

**Label mismatches that are stated up front (more in the report):**
- HemoPI 2.0 and HLPpred 2.0 use the same 100 uM cut but their data are "mammalian RBCs" (Hemolytik records several species), averaged over replicates and ranges; ours is human erythrocytes, median.
- Sources that give only a binary label (Tier B below) carry that source's own definition (a hemolytic annotation, not necessarily an HC50 <= 100 uM). Their agreement with the model-card label is unknown and is not assumed.
- Sources whose negatives are random proteins or unmeasured peptides (Swiss-Prot or UniProt background) are NOT used as test sources (section 3.4).

## 2. Arms (fixed now; the same test peptides for all)

| Arm | What is run | Training data (documented) |
|---|---|---|
| A1 BioQ-Hemo served recipe | The service's own fitted arrays (composition logistic head, ESM-2 650M forest ensemble, quantile grids, blend 0.2 / 0.8) [internal artifact names and paths removed], run through the public `biotox` package. Output = blended rank score. | Pooled data: DBAASP (harvest of 2026-11-27, 14,221 records), Hemolytik 2, HemoPI 2 cross-validation set, TIGER-derived rows ([internal pool list names removed]; the size and per-source composition of the pool are not published). |
| A2 BioQ-Hemo DBAASP-only | `models/biotox-dbaasp-v1` of the public repository (released weights) with its blend score. | DBAASP only: 2,035 labelled peptides plus 7,519 label-free reference sequences. |
| A3 HemoPI 2.0 | Unmodified `hemopi2` PyPI wheel 1.3 (GPL-3.0) in a separate process on a disposable pod, classification mode, default model of the package; score = the package's hemolytic probability. No code or weights copied into any AI3 repo. | 1,926 peptides (DBAASP v3 + Hemolytik 1; HC50 <= 100 uM = hemolytic; 1,540 cross-validation + 386 independent). Whether the final model was refit on all 1,926 is not stated in the paper; both parts are excluded. |
| A4 HLPpred 2.0 | Unmodified repo `sangarajukumar/HLPpred2` (MIT) with the Zenodo 23474229 models (CC BY 4.0), `--task classification` (with MERCI); score = `hemolytic_probability`. Separate process on a disposable pod. | The HemoPI 2 split: `Training.fasta` 1,540 and `Independent.fasta` 386 (classification), and the regression files. |
| A5 composition-only baseline | The 26-feature composition logistic head of the released model (`comp_head.npz` of biotox-dbaasp-v1, no ESM). | DBAASP only. |
| A6 composition-only (service) | The service composition head alone (its quantile-transformed score). | Pooled data (as A1). |
| A7 length-only control | Score = -length (shorter = more hemolytic is NOT assumed; sign fixed by the AUROC of the training pools: the released model card reports length-only AUROC 0.445 on held-out clusters, so score = -length; the sign is fixed now, not by test results). | none |

Third competitor: the review in `HEMO.md` / [internal survey note, file name removed] lists ConsAMPHemo, HEPAD, LysePred (no licence; weights in the repo for the first two), tAMPer (GPL-3.0, needs a predicted structure and DSSP per peptide) and ToxiPep (a toxicity label). None offers a documented prediction command for new peptides without writing a wrapper around its research scripts, and each defines its label differently. The feasibility pass records the reason per tool [that record is not part of this public copy]. A third competitor is added only through a dated amendment, before scoring, and only if it runs unmodified. Tools whose training sets are not run as arms are NOT excluded from being test sources; they are not training sets of any arm.

Arm scores are rank scores; only ranks are used.

## 3. Test peptides

### 3.1 Candidate sources (fixed now; all are already on disk or public; no label is looked at to decide which source stays)

Tier A (the model-card label can be computed from a stated numeric HC50 on human erythrocytes):
- A-TIGER: [internal file path removed] (human RBC HC50 rows from the TIGER database; label `y` as defined in that file: HC50 <= 100 uM).
- A-QMAP: [internal file path removed] (QMAP HC50 consensus, label = consensus <= 100 uM).
- A-DBAASP-NEW: DBAASP records not in the 2026-11-27 harvest. Checked 2026-12-02 16:10: DBAASP's own count (`totalCount` 14,221) equals the local harvest's 14,221 records, so this source is empty.
- A-H2-NEW: records of the Hemolytik 2 Zenodo release of 2026-04-22 (record 19699377, md5 190ec14e...) that are not in the local copy of the Hemolytik 2 table. Checked 2026-12-02: the release's `Hemolytik2_complete_data.csv` has the same byte size (7,745,761) as the local file, so this source is empty (the content is compared by sequence in the purge step anyway).

Tier B (binary label as defined by the source; mismatch with the model-card label is possible and is flagged):
- B-PEPBENCH: PepBenchmark hemolytic classification (4,306 rows, `data/pepbench_hemolytic_cls`) and nc-hemolytic (3,904 rows, `data/nc_hemo`); labels from the benchmark (Peptipedia-derived hemolytic annotation and HC50 < 100 uM rows).
- B-LYSEPRED: the data files of the LysePred repo (`HemoPI1/2/3-1.fasta`, `rathore.fasta`, `rathore2025_external.fasta`, `hlppredfuse-1.fasta`), subject to rule 3.4.
- B-CONSAMP: ConsAMPHemo S1, S2, S3 (not an arm, so these are candidate sources), subject to rule 3.4.
- B-HEPAD: HEPAD Hmp1-3 train and test FASTA, subject to rule 3.4.
- B-TAMPER: tAMPer `tr_pos/tr_neg/val_pos/val_neg`, subject to rule 3.4.
- B-TOXIPEP: ToxiPep `0.8` train/test and the independent set, subject to rule 3.4.

The 340 designed peptides with pig-red-cell measurements of the tAMPer paper are not in its repository and no machine-readable copy was found; not used (and pig cells would be a further label mismatch).
New-literature curation (2025-2026 papers with HC50 tables) was not attempted at scale: the earlier track ([internal notes, names removed]) found that public hemolysis data are overlapping copies of the same DBAASP/Hemolytik records, and a spot search on 2026-12-02 found no machine-readable post-cutoff set. A source may be added only through a dated amendment before scoring.

### 3.2 Purge (applied to every candidate; the same surviving set is used for all arms)

A candidate peptide is removed if it matches any reference sequence by **either** of:
1. exact equality, or
2. near-duplicate: >= 90% identity, defined as the larger of (a) identical positions of a global alignment (match +1, mismatch -1, gap open -2, gap extend -1) divided by the length of the longer sequence, and (b) identical positions in the best local alignment (same scoring) divided by the length of the shorter sequence, the shorter sequence being at least 8 residues; plus (c) the shorter sequence (>= 8 residues) is a contiguous substring of the longer. Pairs are searched with an exact 5-residue seed (this seed is complete for >= 90% identity at length >= 5; shown in the code header).

Reference set = union of:
- R-OURS-SERVICE: every sequence in the service pool lists, in the service's earlier pool versions and in its evaluation sequence lists [internal file names removed], the HemoPI 2 cross-validation and independent files, the local Hemolytik 2 table (all records), and the two third-party hemolysis files, one of them the TIGER file [file names removed] (both are in the reference set; see Amendment 1).
- R-OURS-DBAASP: every sequence of the DBAASP harvest ([internal file name removed], all 14,221 records, monomer sequences) and the list of the released model's sequences [internal file name removed] (labelled training rows plus the label-free reference population of the released model). This is deliberately wider than "labelled training rows": a sequence the model saw in any role counts.
- R-HEMOPI2: `cross_val_dataset.csv`, `independent_dataset.csv` (1,926).
- R-HLPPRED2: `Training.fasta`, `Independent.fasta`, `Training_reg.fasta`, `Independent_reg.fasta`.

Not in the reference set (so that candidate sources are not deleted by themselves): PepBenchmark, QMAP, LysePred, HEPAD, ConsAMPHemo, tAMPer and ToxiPep files, since they are not training data of an arm. TIGER IS in R-OURS-SERVICE (the served pool used TIGER-derived rows), so A-TIGER candidates that are in the pool are removed; this is intended.

Length and alphabet: 6-39 residues (the range accepted by all arms; HemoPI 2 needs >= 6, HLPpred 2.0 <= 39), the 20 standard residues only.

### 3.3 After the purge

- Test peptides that are near-duplicates of each other (same 90% rule) are collapsed to one representative: the first by (length, sequence) order. The choice never looks at a label.
- A peptide that appears in several sources with different labels is dropped (conflict), counted and reported.
- Primary test set P = Tier A survivors. Secondary test set S = Tier B survivors not already in P. Reported separately; never pooled with each other for a headline number.
- Overlap counts per arm (how many candidates each arm's own documented training set removes, and how many each removes uniquely) and the number that survive are reported before any score.
- Frozen before scoring: the list of surviving peptides is written to `data/test_P.tsv` and `data/test_S.tsv`, their sha256 recorded in an amendment, then scoring starts.

### 3.4 Sources with unmeasured negatives are excluded by documentation, not by outcome

A Tier B file is used only if its documentation says both classes are measured peptides (not random Swiss-Prot / UniProt background). Decided from the READMEs and papers now: B-TOXIPEP (negatives from UniProt) is not used; B-TAMPER (negatives from UniProt non-toxic) is not used; HemoPI-1-type files in B-LYSEPRED and B-HEPAD Hmp1 / B-CONSAMP S1 (random non-hemolytic background) are not used; the rest are kept and whatever survives the purge is used. Reasons are listed per file in the report.

## 4. Metrics and statistics

- Primary: AUROC (hemolytic = positive, rank-based, ties by average rank). Secondary: AUPRC (average precision, tied scores form one step; base rate reported next to it).
- Paired bootstrap: 2,000 resamples of the test peptides with replacement, the same indices for every arm, seed 20261202; a resample with only one class is redrawn. 95% interval = 2.5th and 97.5th percentiles. Differences are computed inside each resample (paired), for: A1 minus each of A2-A6; A2 minus A5; A3 minus A4; and each of A1-A4 minus A5.
- No multiplicity adjustment; with several pairs read an interval that only just excludes 0 as weak.
- Operating-point numbers (flags) are not part of the question and are not computed.

## 5. What a result would mean (fixed now)

- **Viability.** The measurement can rank anything only if the test set has >= 60 peptides and >= 15 in each class. Otherwise the report says "too small to rank anything", the numbers are shown as descriptive only, with the same intervals.
- **X ahead of Y**: viable, and the paired AUROC difference has a 95% interval entirely above 0, and the AUPRC point difference has the same sign. **X behind Y**: the mirror. **No clear difference**: anything else (interval contains 0).
- **A rank statement** over three or more arms requires every adjacent pair in the order to be "ahead". **A superiority statement for BioQ-Hemo** requires "ahead" of every competitor and of the composition baseline. The default answer is that neither is supportable.
- A result of "behind" on a viable set is reported as such, in the first line of the report.
- Findings about generalisation hold only for the peptides that survive; they say nothing about peptides that are unlike the test set.

## 6. Known limits stated before the run

- Training-set purge is by sequence similarity to the sources we can read. A competitor's training set that is not public (HemoPI 2's final refit, the TIGER subset used in our pool) is approximated by the documented files; leakage through unrecorded sources cannot be excluded.
- ESM-2 was pre-trained on UniRef50 and can contain a test peptide; this holds for A1, A2 and HemoPI 2's ESM-2-t6 variant alike and is not controlled.
- Model-card label vs source label differences (section 1). Hemolysis assays differ in cell donor, buffer and cell fraction; none is harmonised.
- A test set drawn from sources that overlap DBAASP/Hemolytik by construction may be small and unrepresentative.

## Amendment log

| # | Date (KST) | Change | Made before any scoring? |
|---|---|---|---|
| 0 | 2026-12-02 16:19 | Protocol written. (First version stamped 16:35 by mistake, corrected in Amendment 3.) | yes |
| 1 | 2026-12-02 16:20 | Wording fix in 3.2: the garbled clause about the TIGER file [file name removed] replaced by the intended rule (both third-party hemolysis files are reference sequences, because the served pool used TIGER-derived rows; section 3.2 already said TIGER is in R-OURS-SERVICE). No rule, source or arm changed. | yes |
| 2 | 2026-12-02 16:29 | **Result of the pre-registered purge, and reduced analyses.** `code/purge.py` (log `logs/purge_report.json`, `logs/purge_stdout.txt`) gave: Tier A (measured human-RBC HC50 labels; TIGER, QMAP) **0 survivors**, so the primary set P is empty (sha256 of the empty `data/test_P.tsv` 48fa4280...). Tier B gave 4,724 survivors with 41 positives and 4,683 negatives (`data/test_S.tsv`, sha256 6edcc9ec...); the survivors are not Hemolytik 2 / DBAASP records (those are in the reference set), and examples read as sampled background sequences (an example sequence is not reproduced here), the documented negative-sampling pool of PepBenchmark (appendix D.2), random UniProt negatives of HLPpred-Fuse and background peptides of ConsAMPHemo S3. By rule 3.4 (negatives must be measured peptides) **set S is inadmissible**: no label of a surviving negative can be traced to a hemolysis measurement, and any Hemolytik 2 negative was already purged. Because P is empty, the "same peptides for every arm" design cannot be met. A diagnostic (`code/subset_overlap.py`, `logs/subset_overlap.json`; sequence overlap only) showed that no Tier A peptide is clean for both A1 and A2, and that two Tier A subsets are clean for three of the four training sets. **Added, before any model was scored:** reduced analysis **R1** = Tier A peptides clean for A1 (service pool), A3 (HemoPI 2) and A4 (HLPpred 2); arms scored on R1: A1, A3, A4, A6, A7. Reduced analysis **R2** = Tier A peptides clean for A2 (DBAASP-only incl. its reference list), A3 and A4; arms scored on R2: A2, A3, A4, A5, A7. Arms whose training or reference sequences contain the peptides of a set are not scored on it (A2 and A5 on R1; A1 and A6 on R2), because that would be leakage in their favour. Built by `code/make_reduced_sets.py` with the same near-duplicate rule, merged TIGER+QMAP candidates, 37 label conflicts between sources dropped, near-duplicates collapsed: **R1 n=84 (62 hemolytic / 22 not; all from QMAP), sha256 0062a5d7...f6fd9f93; R2 n=82 (30 hemolytic / 52 not; all from TIGER), sha256 aa9602fe...b42872de** (files `data/test_R1.tsv`, `data/test_R2.tsv`). Comparisons (paired, section 4 unchanged): on R1 A1-A3, A1-A4, A1-A6, A1-A7, A3-A4, A3-A6, A4-A6; on R2 A2-A3, A2-A4, A2-A5, A2-A7, A3-A4, A3-A5, A4-A5. Viability and interpretation rules of section 5 apply to each set separately. **Disclosure: this amendment was made after the purge counts, including class counts, were seen, and before any score exists; R1 and R2 are post-hoc relative to the primary analysis (which is empty) and are exploratory in that sense. A1 and A2 can never be compared with each other on the same peptides.** | yes (no score existed) |
| 3 | 2026-12-02 16:29 | Timestamp correction (applied to amendments 0-2; amendment 2 first carried 16:31 and this one 16:32, again estimates later than the clock; all times in this log are now taken from `date` or file modification times): the header and amendments 0 and 1 first carried estimated times (16:35, 16:40) later than the real write times; the file modification times are 16:20 for the last edit before this amendment, and the purge ran 16:21-16:26. Corrected above. Nothing else changed. | yes |
| 4 | 2026-12-02 16:36 | Arm details fixed before any scoring (a disposable CPU pod, 8 vCPU / 16 GB; no GPU was available) [pod name and GPU inventory details removed]. **A3 HemoPI 2.0:** `hemopi2` PyPI 1.3 (wheel sha256 to be checked against `53ee834b...6feb34b` from the survey), job 1 (predict), the package default model 4 (Hybrid2 = ESM2-t6 + MERCI) is the arm's score; model 2 (RF + MERCI, the variant the paper calls best) is run too and reported as a secondary variant of the same arm, without any ranking claim from it. Score = the package's hybrid score column. **A4 HLPpred 2.0:** repository commit as cloned (recorded), Zenodo 23474229 classification models, `predict.py --task classification`, `--device cpu`; if it cannot run on this pod (16 GB RAM against the documented ~21 GB at batch 386) the arm is reported as "not run" with the reason; it is not replaced by another tool. BioQ arms (A1, A2, A5, A6, A7) are scored first and their raw scores saved before any competitor score is looked at. No third competitor was added. | yes (no score existed) |
| 5 | 2026-12-02 16:52 | Logged after the BioQ arms and HemoPI 2.0 were scored (HLPpred 2.0 not yet scored). Everything below is EXPLORATORY and not pre-registered: (i) arm A7f = length with the sign flipped (score = +length), added because the pre-registered sign (-length) gave AUROC far below 0.5 on R1 (length is positively associated with the label there, unlike on the DBAASP held-out clusters); (ii) pairs A1-A3b / A2-A3b (the secondary HemoPI 2 variant) and X-A7f. The pre-registered pairs, arms, sets and rules are unchanged; verdict words for the exploratory rows are shown but carry no claim. HemoPI 2.0 model 2 first failed because the package calls `python3` for a descriptor script (numpy missing in the system python); fixed by putting the venv first on PATH, nothing else changed; the first model-4 R1 output was produced before that fix and was regenerated with the fixed script (same model, same inputs). | no (BioQ and HemoPI 2.0 scores existed; HLPpred 2.0 did not) |
| 6 | 2026-12-02 17:19 | **A4 HLPpred 2.0 was not run to a score.** Setup was completed as documented (repo commit e33bfe250ec0, Python 3.9 venv, CPU torch 1.13.1, classification archives from Zenodo 23474229 fetched through a different machine because Zenodo answered the pod's address with HTTP 403, md5 sums verified, ESM-2 t6/t12/t30/t33 weights downloaded and run), but the process was killed with exit 137 (out of memory) while loading ESM-2 3B in fp32 on the 15.7 GB pod; the README states ~21 GB host RAM. No swap could be enabled in the container, CPU pod sizes stop at 16 GB and no GPU pod was available. Per Amendment 4 the arm is reported as not run and not replaced; no HLPpred 2.0 number exists. No third competitor was run (ConsAMPHemo, HEPAD, tAMPer need wrappers, an old Python 3.8 + pycaret environment or a structure pipeline; adding HEPAD or ConsAMPHemo would also need their training sets added to the purge and new test-set hashes). The pod was deleted at 17:19. | n/a (no HLPpred 2.0 score exists) |
