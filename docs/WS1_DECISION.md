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
