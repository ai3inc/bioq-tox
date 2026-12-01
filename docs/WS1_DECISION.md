# WS1 decision note: should the service serve the DBAASP-only open model?

Status: **PRE-REGISTRATION** (this section was committed before any model of this workstream was trained or scored; the
results and the verdict are appended below it in a later commit, so `git log -p docs/WS1_DECISION.md` shows the order).

## Question

The BioQ service serves a hemolysis model trained on a pool (DBAASP + Hemolytik 2 + HemoPI 2) whose weights we cannot
publish. A model trained on DBAASP alone (free to use with attribution) can be published under Apache-2.0. If the two are
about equally good, the service should serve the open model, so that "the model we serve" and "the model we released" are
the same thing.

## Fixed before the numbers

**Data and recipe.** Training rows: DBAASP human-erythrocyte hemolysis, 50%-lysis rows only, units converted to uM
(ug/ml with the peptide's own mass), per-sequence median, label 1 = median HC50 <= 100 uM, weight = min(n, 4)
(`biotox/data_dbaasp.py`). Model: the recipe of `biotox/train.py` unchanged (26 composition features + logistic regression
C=0.1 balanced; five forests of 500 trees, leaf 3, balanced, on ESM-2 650M layer 33; quantile grids; 0.2 / 0.8 blend). No
hyper-parameter is tuned on any evaluation set. The grid reference population is label-free and DBAASP-only (DBAASP
sequences that are not training rows).

**Evaluation sets.**
1. *Untouched held-out clusters.* Training sequences are clustered at identity 0.60 (`eval/bands.identity`, single linkage,
   so no pair across two clusters reaches 0.60); 20% of the clusters, drawn with seed 20261201, are set aside before any
   fitting, evaluated once with a model fitted on the other 80%, and never used for any choice. The released weights are
   then refitted on all labelled rows (so the held-out numbers describe an 80% model).
2. *Five-fold cluster-grouped CV* (whole clusters per fold) on the 80%, and *five-fold random CV* with each test peptide
   banded by its identity to its own fold's training rows (new < 0.60, related 0.60-0.99, in training >= 0.99).
3. *QMAP* (1,374 peptides with a consensus HC50, the union of its five frames, as in `c646f_qmap_union.py`): rank
   correlation |rho| of the blend score with log10 HC50, per band of identity to **each model's own training set**
   (>= 0.99 / 0.60-0.99 / < 0.60), for the open model and for the service's pooled model, same peptides, same
   embeddings, same identity function. QMAP is DBAASP-derived, so many rows are in training for the open model and for the
   service model: the in-training rows are reported as such and are not used in the decision.

Metrics: AUROC and average precision with bootstrap CIs (cluster bootstrap where clusters exist), next to three trivial
baselines (length only, composition-only logistic regression, best-hit identity to the training positives).

## The rule (verbatim from the task, with its two ambiguities closed)

Replace the served model **only if both** hold:

* **R1 (QMAP).** `mean(|rho|_open - |rho|_service)` over the two bands 0.60-0.99 and < 0.60 is >= -0.03. (Each model is
  banded by its own training set, as in the service's published numbers. A common-novelty comparison on peptides that are
  new to both training sets is reported as a supplement and is not part of the rule.)
* **R2 (held-out AUROC).** On the untouched held-out clusters, `AUROC_open >= AUROC_service - 0.02`, where the service
  model is evaluated on the **same peptides restricted to those under 0.60 identity to the service's own pool** (the
  service saw DBAASP, so on the unrestricted set it would be in training and the comparison would favour it). If that
  restricted set has fewer than 100 peptides or fewer than 25 of either class, R2 is "not decidable" and the verdict is
  "do not replace yet".

Point estimates decide; the 95% CIs of both differences are reported, and a difference whose CI reaches past the margin is
flagged as "within noise" rather than hidden. Anything that fails or is undecidable means: keep serving the pooled model
for now. The open model is published either way, with its own measured numbers.

Nothing is deployed by this workstream.

### Addendum 1 to the pre-registration (written before any QMAP or held-out number of either model was computed)

* **The service's training set** for the identity bands is the group-representative sequences of the service's v3 pool
  (`human_hemo_comp_v3/pool.npz`, 4,272 sequences; it contains the 2,328 sequences of the v2 pool the ESM forest was
  grown on, so it is the superset). Using the v3 pool is also what the service's published QMAP figures used, so those
  figures can be reproduced as a check on the pipeline. The service's arrays (`human_hemo_comp_final/head.npz`,
  `human_hemo_pool_rf_v3/esm_rf_ens5.npz`, `human_hemo_blend3/grids.npz`) are byte-identical to the copies inside the live
  image (sha256 compared), and the blend is the deployed form: fixed grids, 0.2 / 0.8.
* **QMAP rows**: the 1,374 consensus-HC50 peptides contain 49 with a non-standard residue (X). A served model refuses
  those, so both models are compared on the 1,325 standard-residue peptides. The service's published 1,374-row figures are
  quoted for reference only.
* Both models score the **same freshly computed ESM-2 vectors** (pinned revision, layer 33, mean excluding start/end
  tokens, fp32 on CPU), not the older caches.

---

## RESULTS (appended after the numbers were computed; everything above this line is unchanged since its commits)

Internal note: it names the service's pooled model and its training sources in aggregate (no sequences, no data). Read it
before deciding whether it belongs in the public repository; the public-facing numbers are in `MODEL_CARD.md`.

### What was built

`models/biotox-dbaasp-v1/` (Apache-2.0): the `biotox/train.py` recipe on 2,035 DBAASP peptides (694 hemolytic), 2,500 trees
(4.1 MB compressed), a composition head, 999-knot grids from a label-free DBAASP-only reference of 7,519 sequences, and an
experimental cytotoxicity head. Embeddings: pinned ESM-2 650M (model.safetensors sha256 `a08adabb...` checked against the
Hugging Face LFS hash), fp32 on CPU, in a throw-away pod. Every number below comes from `scripts/build_dbaasp_v1.py` (open
repo) and the private `compare_service.py`; the pipeline check is that the same code reproduces the service's published
QMAP figures exactly (see "Checks").

### Held-out clusters (untouched, 408 peptides, 135 hemolytic, 247 clusters; open model fitted on the other 80%)

| | AUROC (95% CI) | AP (95% CI) |
|---|---|---|
| Open blend | 0.792 (0.721-0.865) | 0.658 (0.555-0.764) |
| Open ESM forest alone | 0.784 (0.714-0.855) | 0.654 (0.553-0.757) |
| Open composition alone | 0.741 (0.653-0.830) | 0.569 (0.457-0.698) |
| Length only / best hit to positives | 0.445 / 0.647 | 0.306 / 0.475 |

All 408 are under 0.60 identity to the open model's training rows by construction (largest identity 0.593).

**R2 is not decidable.** Of the 408 held-out peptides, 360 are identical to rows of the service's pool (identity >= 0.99), 48
are related (0.60-0.99) and **0 are under 0.60**. The pre-registered restricted set is empty, so the service cannot be
scored on sequences it has not seen with this data. (Unrestricted, for information only and favouring the service: service
blend AUROC 0.838, open 0.792, paired difference -0.046, 95% CI -0.093 to +0.005.)

### QMAP, 1,325 standard-residue peptides, |rho| of the blend with log10 HC50, each model banded by its own training set

| band (identity to the model's own training set) | open model | service model |
|---|---|---|
| >= 0.99 (in training) | n 937: 0.723 (0.673-0.762) | n 1,019: 0.733 (0.699-0.762) |
| 0.60-0.99 (related) | n 53: 0.393 (0.167-0.613) | n 177: 0.584 (0.461-0.686) |
| < 0.60 (new) | n 335: 0.308 (0.179-0.420) | n 129: 0.331 (0.118-0.521) |

**R1:** mean over the two bands of (open - service) = **-0.107** (95% CI -0.259 to +0.041); per band -0.191 (related) and
-0.023 (new). The margin is -0.03. **R1 does not hold** by its point estimate. The CI includes zero and also includes the
margin, so "worse by 0.107" is not established either; it is also not shown to be within 0.03.

### The rule

| | result | holds? |
|---|---|---|
| R1 (QMAP, mean |rho| difference >= -0.03) | -0.107 | **no** |
| R2 (held-out AUROC within 0.02) | restricted set empty (n = 0) | **not decidable** |

**Verdict by the pre-registered rule: do not replace the served model yet.**

### Supplements (not pre-registered; exploratory, read with the sample sizes)

* **Peptides new to both training sets** (the service's 129 "new" peptides are all also new to the open model): |rho| open
  0.070 (0.004-0.310), service 0.331 (0.118-0.521); paired difference -0.261 (95% CI -0.359 to +0.017). As a hemolytic /
  not (HC50 <= 100 uM) ranking: AUROC open 0.438 (0.303-0.575), service 0.602 (0.467-0.734), 129 peptides, 88 hemolytic.
  Both are weak; the open model shows no detectable signal here and the service a modest one.
* The open model's "new" band (335) is easier for it than the same label for the service because 206 of its 335 are
  related to or inside the service's pool: on those 206, |rho| open 0.467, service 0.744. The service's advantage
  there is coverage of those peptides by its extra sources, not shown generalisation.
* All 1,325 peptides pooled (mostly in training for both): |rho| open 0.658, service 0.699; AUROC for HC50 <= 100 uM open
  0.812, service 0.874.
* Open model on its own data (cluster-grouped 5-fold CV, 1,627 peptides): AUROC 0.777 (0.743-0.809), per-fold 0.70-0.86.
  Random 5-fold CV by identity to the fold's training rows: new 0.792 (n 741), related 0.861 (n 886).
* **The "new" band is less new than it sounds.** `eval/bands.identity` is a lower bound. With a BLOSUM62 local alignment,
  88-95% of the "new" peptides (CV, held-out, QMAP) have a training peptide at >= 0.60 identity; but so do 75% of composition-preserving
  shuffles of the held-out peptides (median 0.625), so that threshold is uninformative for 10-30-residue peptides. The
  real median is 0.80 against 0.625 for shuffles, i.e. DBAASP peptides do have relatives that shuffles do not. On the
  150 grouped-CV peptides under 0.60 even by that lenient measure, AUROC is 0.59 (0.44-0.71): weak, wide.

### Checks that the comparison is sound

* The service's arrays are byte-identical to the copies in the live image (sha256).
* The same pipeline on the 1,374-peptide set with the old embedding caches reproduces the service's published QMAP figures to
  four decimals (n / |rho|: 1,019 / 0.7227, 197 / 0.5576, 158 / 0.3284).
* Fresh embeddings agree with those old caches to < 1e-4 relative L2 for 1,323 of 1,325 peptides (two long peptides, 69 and
  133 residues, differ), so the open and the service model were scored on the same vectors.
* Cluster-grouped splits leak nothing under the identity function: 0 test peptides at >= 0.60 to their training rows.

### Recommendation

1. **Do not swap the served model for `biotox-dbaasp-v1` now.** By the pre-registered rule one component fails and the other
   cannot be evaluated. The open model is above the trivial baselines on new clusters (cluster-grouped CV 0.777 against 0.682
   for the best baseline, composition alone; held-out clusters 0.792 against 0.741 for composition alone, whose intervals
   overlap), but on peptides new to both training sets it shows no detectable signal where the service shows a modest one,
   and it is behind on the related band.
2. **Publish the open weights as what they are**: a DBAASP-only model with its own numbers (`MODEL_CARD.md`), not as "the
   model BioQ serves". Keep the README sentence that the service's pooled model is not released.
3. **To make "served = released" true**, the two routes are (a) written confirmation from the Hemolytik 2 and HemoPI 2
   authors, after which the pooled model can be released and this question disappears, or (b) more clearly licensed hemolysis
   data for the open model. In both cases re-run this rule on a test set neither model has seen: a later DBAASP download
   (records added after the 2026-11-27 harvest) is such a set and would make R2 decidable.

### Not verified

* Any evaluation on non-DBAASP sources (Hemolytik, HemoPI 2, TIGER): excluded by the data-terms instruction of this
  workstream, so there is **no independent-laboratory evidence** for either model here.
* QMAP is DBAASP-derived; the "new" bands are the only rows not seen by a model, and they are few (335 / 129).
* GPU / fp16 embeddings: the released canary vectors are fp32 on CPU; scores from `EsmEmbedder` on a GPU (it casts to half)
  were not compared.
* The released forest was fitted on all rows, so its held-out numbers are those of the 80% model.
