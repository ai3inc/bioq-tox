# Model card: BioQ-Toxin, protein toxin-likeness (version 0.1; "BioTox-Toxin" in releases 0.3.x, `ptox-toxin` in the BioQ service)

A screening signal: **does a protein of 36 to 1000 residues look like a known natural toxin?** It scores a sequence against what UniProt/Swiss-Prot annotates as "Toxin" (keyword KW-0800). It is not proof of toxicity and it is not proof of safety.

Apache-2.0 for code and weights; trained on UniProtKB/Swiss-Prot (CC BY 4.0, see [DATA_PROVENANCE_TOXIN.md](DATA_PROVENANCE_TOXIN.md) and [NOTICE](NOTICE)). Every number below is generated from `results/` by code; the protocol was written down before any score was computed ([docs/TOXIN_PREREGISTRATION.md](docs/TOXIN_PREREGISTRATION.md)).

## In one paragraph
Two arms: a **homology arm** (best MMseqs2 hit to a known toxin, scored by the fraction of the query that is identical to the hit) and a **learned arm** (ESM-2 650M embedding, logistic regression). The pre-registered selection rule chose the learned arm alone. On toxins created in UniProt after 2022 (a time test, banded by identity to the nearest training sequence) the learned arm separates toxins from non-toxins with AUROC 0.961 overall and 0.945 [0.927, 0.962] where nothing in the training set is similar (identity band below 0.30), where homology alone has no signal (0.557). **But** a model that knows only the organism's lineage reaches 0.946 on the same test, and the learned arm is not significantly better than it (difference +0.016, interval -0.007 to +0.042). Inside one taxon group the AUROC is 0.83 (time test) and 0.90 (cluster test). At the "flag" threshold (about 1% of non-toxins) it flags 50% of the new toxins (33% of those unlike anything in training). On 1,000 public designed proteins from the PDB it flags 0.8% and calls a further 7.7% out of domain (section "False positives on real designed proteins"); that is a small, self-selected set, and the model's detection ability was not measured on designs.

## Use
* Input: one protein, 36 to 1000 residues, the 20 standard amino acids. Shorter peptides: see "Short peptides" below (ToxinPred 3.0 is the better-supported choice up to 35 residues).
* Output per sequence: a score in 0 to 1 (the share of out-of-fold non-toxins that score lower; **not a probability**), a call (`flag`: score of at least 0.99; `unsure`: 0.95 to below 0.99; `clear`: below 0.95; `out_of_domain`: the sequence resembles nothing the model was built from), the identity band of the nearest training sequence (`in` at least 0.60, `near` 0.30 to 0.60, `out` below 0.30), and the nearest known toxin (UniProt accession, identity, coverage, keyword family).
* `clear` means "no toxin-likeness detected by this method". It never means safe. `flag` means "looks like a known toxin family, look at it", not "is toxic".
* The model gives no guidance on how to change a sequence to move a score, and a service built on it should not either.

## Method
* Data: 5,509 toxins and 50,381 sampled non-toxins from Swiss-Prot release 2026_04 (matched to the toxins' length and taxonomic mix; see the provenance file).
* Learned arm: ESM-2 650M (`facebook/esm2_t33_650M_UR50D` at revision `08e4846e537177426273712802403f7ba8261b6c`, layer 33, mean over the residues excluding the start and end tokens, float32), standardised, logistic regression with C = 0.01, balanced class weights. Weights: `weights/toxin-0.1/lr_head.npz` (1,280 coefficients).
* Homology arm: `mmseqs search -s 7.5 -e 1e-3 --max-seqs 500 -a` against the training sequences; score = largest (identity x query coverage) to a toxin. MMseqs2 (GPL-3.0) is an external program, not included.
* Score: the empirical CDF of the learned arm's raw score over out-of-fold non-toxins. Calls and the out-of-domain distance (Mahalanobis distance in embedding space, 99.5th percentile of held-out sequences) are fixed from held-out data, never from the training rows.
* Deployed model: the same recipe refitted on all 55,890 sequences; thresholds from 5-fold out-of-fold scores grouped by 30% clusters. The deployed weights have no held-out evaluation of their own: the numbers below are those of the protocol model trained on the pre-2023 training clusters (38,083 sequences).

## How it was evaluated
Selection used validation clusters only; the test sets were used once, after the rule and every threshold were frozen and committed (`results/selected.json`, `results/final_run.json`).
* **Time test**: every Swiss-Prot entry created from 2023-01-01 that passes the filters: 278 toxins and 6,097 non-toxins (natural prevalence 4.4%).
* **Cluster test**: 30%-identity clusters held out from training and validation: 402 toxins, 8,148 non-toxins (matched sample).
* **Bands**: each test sequence is placed by `identity x coverage` of its best MMseqs2 hit among the training sequences of either label: below 0.30, 0.30-0.60, 0.60-0.90, at least 0.90.
* Intervals: 95% percentile intervals of a bootstrap that resamples whole 30% clusters. Bands with fewer than 10 toxins or 10 non-toxins carry no interval.
* Baselines are shown next to every arm: length, composition, composition forest, taxonomy, 1-NN, random.

## Results: time test
AUROC (95% cluster-bootstrap interval)

| arm | <0.30 (n=5258, tox 142) | 0.30-0.60 (n=808, tox 78) | 0.60-0.90 (n=212, tox 41) | >=0.90 (n=97, tox 17) | all (n=6375, tox 278) |
|---|---|---|---|---|---|
| homology: best MMseqs2 hit to a training toxin | 0.557 [0.527, 0.598] | 0.960 [0.910, 0.989] | 0.990 [0.968, 1.000] | 0.988 [0.960, 1.000] | 0.764 [0.703, 0.823] |
| 1-NN over toxins and non-toxins | 0.643 [0.586, 0.689] | 0.967 [0.929, 0.991] | 0.994 [0.982, 1.000] | 0.999 [0.992, 1.000] | 0.804 [0.759, 0.846] |
| **ESM-2 + logistic regression (selected)** | 0.945 [0.927, 0.962] | 0.974 [0.948, 0.992] | 0.992 [0.982, 0.998] | 0.987 [0.962, 1.000] | 0.961 [0.949, 0.973] |
| ESM-2 + random forest (not selected) | 0.965 [0.950, 0.978] | 0.986 [0.970, 0.995] | 0.998 [0.992, 1.000] | 0.990 [0.967, 1.000] | 0.978 [0.967, 0.986] |
| blend homology + LR | 0.942 [0.924, 0.960] | 0.977 [0.951, 0.994] | 0.997 [0.992, 1.000] | 0.988 [0.965, 1.000] | 0.963 [0.948, 0.977] |
| blend homology + forest | 0.960 [0.945, 0.973] | 0.986 [0.970, 0.996] | 0.999 [0.995, 1.000] | 0.990 [0.967, 1.000] | 0.974 [0.962, 0.983] |
| length only | 0.576 [0.489, 0.649] | 0.607 [0.499, 0.698] | 0.583 [0.457, 0.706] | 0.616 [0.413, 0.778] | 0.587 [0.529, 0.637] |
| composition + length (logistic) | 0.632 [0.501, 0.758] | 0.838 [0.699, 0.927] | 0.857 [0.749, 0.937] | 0.904 [0.783, 0.984] | 0.740 [0.647, 0.823] |
| composition forest (residues + dipeptides) | 0.810 [0.751, 0.864] | 0.911 [0.834, 0.962] | 0.981 [0.958, 0.997] | 0.987 [0.962, 1.000] | 0.877 [0.837, 0.914] |
| taxonomy only (lineage names) | 0.911 [0.864, 0.951] | 0.975 [0.943, 0.992] | 0.980 [0.952, 0.996] | 0.962 [0.910, 0.994] | 0.946 [0.918, 0.969] |
| taxonomy + length | 0.869 [0.813, 0.916] | 0.959 [0.916, 0.984] | 0.973 [0.940, 0.993] | 0.946 [0.884, 0.990] | 0.920 [0.884, 0.950] |
| LR, taxon-group-balanced weights (post hoc) | 0.850 [0.808, 0.889] | 0.940 [0.888, 0.977] | 0.971 [0.944, 0.991] | 0.945 [0.878, 0.990] | 0.893 [0.864, 0.916] |
| random scores | 0.512 [0.455, 0.563] | 0.560 [0.480, 0.623] | 0.420 [0.331, 0.515] | 0.585 [0.415, 0.724] | 0.520 [0.484, 0.554] |

AUPRC

| arm | <0.30 (n=5258, tox 142) | 0.30-0.60 (n=808, tox 78) | 0.60-0.90 (n=212, tox 41) | >=0.90 (n=97, tox 17) | all (n=6375, tox 278) |
|---|---|---|---|---|---|
| homology: best MMseqs2 hit to a training toxin | 0.081 [0.048, 0.143] | 0.797 [0.538, 0.952] | 0.921 [0.768, 1.000] | 0.855 [0.661, 1.000] | 0.460 [0.345, 0.589] |
| 1-NN over toxins and non-toxins | 0.060 [0.041, 0.097] | 0.837 [0.659, 0.943] | 0.973 [0.914, 1.000] | 0.993 [0.960, 1.000] | 0.459 [0.355, 0.567] |
| **ESM-2 + logistic regression (selected)** | 0.371 [0.278, 0.482] | 0.848 [0.722, 0.942] | 0.971 [0.925, 0.994] | 0.937 [0.808, 1.000] | 0.612 [0.528, 0.696] |
| ESM-2 + random forest (not selected) | 0.535 [0.435, 0.643] | 0.893 [0.791, 0.961] | 0.991 [0.971, 1.000] | 0.952 [0.822, 1.000] | 0.761 [0.686, 0.832] |
| blend homology + LR | 0.294 [0.224, 0.389] | 0.860 [0.732, 0.952] | 0.990 [0.967, 1.000] | 0.941 [0.814, 1.000] | 0.671 [0.569, 0.767] |
| blend homology + forest | 0.370 [0.295, 0.469] | 0.900 [0.790, 0.967] | 0.995 [0.979, 1.000] | 0.952 [0.822, 1.000] | 0.716 [0.619, 0.802] |
| length only | 0.041 [0.026, 0.065] | 0.133 [0.077, 0.228] | 0.269 [0.137, 0.443] | 0.296 [0.125, 0.522] | 0.064 [0.047, 0.089] |
| composition + length (logistic) | 0.119 [0.075, 0.186] | 0.631 [0.327, 0.819] | 0.647 [0.437, 0.827] | 0.782 [0.540, 0.940] | 0.332 [0.212, 0.465] |
| composition forest (residues + dipeptides) | 0.241 [0.157, 0.362] | 0.715 [0.449, 0.873] | 0.950 [0.883, 0.990] | 0.938 [0.794, 1.000] | 0.541 [0.426, 0.655] |
| taxonomy only (lineage names) | 0.398 [0.296, 0.525] | 0.874 [0.661, 0.957] | 0.928 [0.830, 0.985] | 0.808 [0.514, 0.971] | 0.659 [0.543, 0.761] |
| taxonomy + length | 0.244 [0.172, 0.345] | 0.769 [0.504, 0.921] | 0.895 [0.769, 0.975] | 0.750 [0.420, 0.961] | 0.531 [0.406, 0.660] |
| LR, taxon-group-balanced weights (post hoc) | 0.117 [0.079, 0.173] | 0.635 [0.396, 0.878] | 0.801 [0.638, 0.962] | 0.839 [0.635, 0.966] | 0.266 [0.204, 0.346] |
| random scores | 0.030 [0.020, 0.044] | 0.118 [0.064, 0.195] | 0.168 [0.107, 0.253] | 0.384 [0.167, 0.578] | 0.048 [0.036, 0.063] |
| prevalence (AUPRC of a random score) | 0.027 | 0.097 | 0.193 | 0.175 | 0.044 |

Recall (realised false-positive rate) at the arm's own 1% / 5% threshold

| arm (threshold at 1% / 5% of validation non-toxins) | <0.30 | 0.30-0.60 | 0.60-0.90 | >=0.90 | all |
|---|---|---|---|---|---|
| homology: best MMseqs2 hit to a training toxin | 0.007 (0.000) / 0.127 (0.013) | 0.872 (0.068) / 0.962 (0.078) | 1.000 (0.094) / 1.000 (0.099) | 1.000 (0.050) / 1.000 (0.050) | 0.457 (0.011) / 0.543 (0.024) |
| 1-NN over toxins and non-toxins | 0.077 (0.008) / 0.077 (0.008) | 0.821 (0.040) / 0.821 (0.040) | 0.951 (0.018) / 0.951 (0.018) | 0.941 (0.013) / 0.941 (0.013) | 0.468 (0.012) / 0.468 (0.012) |
| **ESM-2 + logistic regression (selected)** | 0.331 (0.013) / 0.739 (0.085) | 0.564 (0.007) / 0.949 (0.081) | 0.829 (0.012) / 1.000 (0.076) | 0.765 (0.013) / 1.000 (0.062) | 0.496 (0.012) / 0.853 (0.084) |
| ESM-2 + random forest (not selected) | 0.345 (0.005) / 0.831 (0.068) | 0.808 (0.014) / 0.987 (0.090) | 0.805 (0.000) / 1.000 (0.088) | 0.765 (0.025) / 1.000 (0.062) | 0.568 (0.006) / 0.910 (0.072) |
| composition forest (residues + dipeptides) | 0.077 (0.001) / 0.289 (0.020) | 0.385 (0.005) / 0.756 (0.088) | 0.707 (0.000) / 0.854 (0.029) | 0.765 (0.025) / 0.882 (0.025) | 0.299 (0.002) / 0.540 (0.028) |
| taxonomy only (lineage names) | 0.120 (0.001) / 0.739 (0.041) | 0.513 (0.007) / 0.962 (0.055) | 0.537 (0.012) / 0.976 (0.129) | 0.706 (0.062) / 1.000 (0.163) | 0.327 (0.003) / 0.853 (0.047) |


How to read it. (1) Where the nearest training sequence is below 30% identity (more than half of the new toxins: 142 of 278), homology has no signal (AUROC 0.56); the learned arm does. (2) From 0.30 identity upward homology is as good as the learned arm (paired differences below). (3) On the time test the taxonomy-only baseline is as high as the learned arm in every band (paired differences below; on the cluster test the learned arm is higher by 0.03 overall, interval 0.01 to 0.06): in this benchmark the organism tells most of the story, and the benchmark cannot show how much of the learned arm's score is toxin-specific. (4) The forest arm scored higher than the logistic arm on this test (AUROC 0.978 against 0.961); the pre-registered rule had chosen the logistic arm on validation, and on the cluster test the order is reversed (forest 0.981, logistic 0.987), so the choice is not changed after seeing the test.

Paired AUROC difference of the learned arm (selected) against homology:

| test | band | AUROC difference [95% interval] |
|---|---|---|
| time test | all | +0.198 [+0.145, +0.252] |
| time test | <0.30 | +0.387 [+0.348, +0.418] |
| time test | 0.30-0.60 | +0.014 [-0.006, +0.051] |
| time test | 0.60-0.90 | +0.003 [-0.011, +0.022] |
| time test | >=0.90 | -0.001 [-0.029, +0.026] |
| cluster test | all | +0.180 [+0.122, +0.252] |
| cluster test | <0.30 | +0.317 [+0.244, +0.390] |
| cluster test | 0.30-0.60 | +0.006 [-0.006, +0.027] |
| cluster test | 0.60-0.90 | -0.005 [-0.029, +0.001] |

The learned arm adds something over homology only where homology has no hit (below 0.30); from 0.30 up the intervals contain 0.

Paired AUROC difference of the learned arm against other arms (post hoc, computed after the test, same bootstrap; bands with at least 10 toxins and 10 non-toxins):

| test | band | LR minus taxonomy-only | LR minus composition forest | LR minus forest arm |
|---|---|---|---|---|
| time test | all | +0.016 [-0.007, +0.042] | +0.084 [+0.053, +0.118] | -0.016 [-0.025, -0.009] |
| time test | <0.30 | +0.034 [-0.007, +0.078] | +0.135 [+0.089, +0.187] | -0.020 [-0.035, -0.007] |
| time test | 0.30-0.60 | -0.001 [-0.031, +0.033] | +0.062 [+0.020, +0.132] | -0.012 [-0.029, -0.001] |
| time test | 0.60-0.90 | +0.013 [-0.004, +0.038] | +0.011 [-0.002, +0.029] | -0.005 [-0.013, +0.000] |
| cluster test | all | +0.032 [+0.013, +0.057] | +0.069 [+0.043, +0.105] | +0.006 [+0.002, +0.011] |
| cluster test | <0.30 | +0.052 [+0.021, +0.084] | +0.097 [+0.067, +0.130] | +0.011 [+0.004, +0.020] |
| cluster test | 0.30-0.60 | +0.015 [-0.005, +0.046] | +0.042 [+0.016, +0.100] | +0.002 [-0.003, +0.009] |
| cluster test | 0.60-0.90 | -0.008 [-0.030, -0.001] | -0.003 [-0.022, +0.003] | -0.001 [-0.008, +0.005] |

## Results: cluster test
AUROC:

| arm | <0.30 (n=4598, tox 219) | 0.30-0.60 (n=3035, tox 138) | 0.60-0.90 (n=837, tox 44) | >=0.90 (n=80, tox 1) *no interval* | all (n=8550, tox 402) |
|---|---|---|---|---|---|
| homology: best MMseqs2 hit to a training toxin | 0.668 [0.597, 0.739] | 0.983 [0.951, 0.997] | 0.997 [0.987, 1.000] | 1.000 | 0.807 [0.734, 0.866] |
| 1-NN over toxins and non-toxins | 0.746 [0.690, 0.798] | 0.979 [0.938, 0.999] | 0.999 [0.993, 1.000] | 1.000 | 0.897 [0.854, 0.930] |
| **ESM-2 + logistic regression (selected)** | 0.985 [0.978, 0.992] | 0.989 [0.974, 0.996] | 0.992 [0.968, 0.999] | 1.000 | 0.987 [0.979, 0.992] |
| ESM-2 + random forest (not selected) | 0.974 [0.961, 0.985] | 0.987 [0.968, 0.996] | 0.992 [0.967, 0.999] | 0.962 | 0.981 [0.970, 0.989] |
| blend homology + LR | 0.988 [0.981, 0.993] | 0.992 [0.979, 0.998] | 0.994 [0.976, 1.000] | 1.000 | 0.985 [0.968, 0.994] |
| blend homology + forest | 0.981 [0.971, 0.989] | 0.990 [0.973, 0.998] | 0.995 [0.978, 1.000] | 1.000 | 0.981 [0.964, 0.991] |
| length only | 0.635 [0.574, 0.697] | 0.532 [0.382, 0.679] | 0.561 [0.361, 0.766] | 0.956 | 0.591 [0.518, 0.665] |
| composition + length (logistic) | 0.776 [0.707, 0.844] | 0.860 [0.708, 0.940] | 0.955 [0.873, 0.987] | 0.962 | 0.827 [0.762, 0.882] |
| composition forest (residues + dipeptides) | 0.888 [0.852, 0.922] | 0.947 [0.880, 0.978] | 0.994 [0.983, 1.000] | 1.000 | 0.918 [0.877, 0.947] |
| taxonomy only (lineage names) | 0.933 [0.900, 0.967] | 0.975 [0.939, 0.993] | 0.999 [0.995, 1.000] | 1.000 | 0.955 [0.928, 0.976] |
| taxonomy + length | 0.947 [0.921, 0.972] | 0.981 [0.946, 0.997] | 0.999 [0.994, 1.000] | 1.000 | 0.967 [0.949, 0.982] |
| LR, taxon-group-balanced weights (post hoc) | 0.943 [0.919, 0.962] | 0.959 [0.917, 0.981] | 0.931 [0.801, 0.993] | 1.000 | 0.948 [0.921, 0.966] |
| random scores | 0.502 [0.471, 0.535] | 0.494 [0.444, 0.523] | 0.565 [0.424, 0.699] | 0.658 | 0.507 [0.480, 0.532] |

Recall (realised false-positive rate):

| arm (threshold at 1% / 5% of validation non-toxins) | <0.30 | 0.30-0.60 | 0.60-0.90 | >=0.90 | all |
|---|---|---|---|---|---|
| homology: best MMseqs2 hit to a training toxin | 0.027 (0.000) / 0.342 (0.009) | 0.957 (0.008) / 0.971 (0.025) | 1.000 (0.086) / 1.000 (0.101) | 1.000 (0.152) / 1.000 (0.152) | 0.455 (0.013) / 0.632 (0.025) |
| 1-NN over toxins and non-toxins | 0.333 (0.002) / 0.333 (0.002) | 0.862 (0.003) / 0.862 (0.003) | 0.864 (0.003) / 0.864 (0.003) | 1.000 (0.000) / 1.000 (0.000) | 0.575 (0.002) / 0.575 (0.002) |
| **ESM-2 + logistic regression (selected)** | 0.607 (0.005) / 0.890 (0.036) | 0.732 (0.005) / 0.920 (0.025) | 0.727 (0.008) / 0.977 (0.063) | 1.000 (0.025) / 1.000 (0.076) | 0.664 (0.006) / 0.910 (0.035) |
| ESM-2 + random forest (not selected) | 0.484 (0.009) / 0.836 (0.046) | 0.797 (0.009) / 0.899 (0.027) | 0.955 (0.010) / 0.977 (0.049) | 0.000 (0.038) / 1.000 (0.038) | 0.642 (0.009) / 0.873 (0.040) |
| composition forest (residues + dipeptides) | 0.137 (0.005) / 0.425 (0.043) | 0.283 (0.004) / 0.732 (0.032) | 0.773 (0.008) / 0.977 (0.032) | 1.000 (0.000) / 1.000 (0.025) | 0.259 (0.005) / 0.592 (0.038) |
| taxonomy only (lineage names) | 0.498 (0.006) / 0.753 (0.039) | 0.688 (0.002) / 0.804 (0.023) | 0.977 (0.003) / 1.000 (0.024) | 1.000 (0.000) / 1.000 (0.000) | 0.617 (0.004) / 0.799 (0.031) |

(The matched sample's negatives are a harder mix than natural proteins in some groups and an easier one in others; recall and false-positive rates are for that sample. Full tables with AUPRC are in `results/tables.md`.)

## The taxonomy shortcut, and what can be said without it
Swiss-Prot toxins are 91% animal venom proteins and reviewed non-toxins from venomous animals are rare, so the organism predicts the label. Three measurements that remove or reduce that help:

* Only the hardest negatives (same taxon group and length bin as a toxin; AUROC with 95% interval):

| test | n | toxins | learned arm | homology | taxonomy | composition forest |
|---|---|---|---|---|---|---|
| time test | 592 | 278 | 0.866 [0.823, 0.908] | 0.725 [0.657, 0.790] | 0.845 [0.788, 0.899] | 0.825 [0.769, 0.873] |
| cluster test | 1429 | 402 | 0.966 [0.948, 0.979] | 0.790 [0.712, 0.854] | 0.888 [0.827, 0.936] | 0.907 [0.869, 0.938] |

* Inside one taxon group (macro-average AUROC over the groups that have at least 10 toxins and 10 non-toxins):

| test | groups | learned arm | forest arm | homology | taxonomy | composition forest | LR, group-balanced (post hoc) |
|---|---|---|---|---|---|---|---|
| time test | 6 (Acari, Cnidaria, Diptera, Hymenoptera, Lepidoptera, Scorpiones) | 0.831 | 0.867 | 0.608 | 0.755 | 0.657 | 0.769 |
| cluster test | 4 (Cnidaria, Hymenoptera, Magnoliopsida, Staphylococcus) | 0.899 | 0.855 | 0.827 | 0.798 | 0.826 | 0.829 |

* A logistic regression trained with weights that give both classes the same taxon-group composition (post hoc) reaches 0.893 on the time test overall and 0.850 in the below-0.30 band: the part of the learned score that does not lean on taxon-correlated features is lower than the headline.

Also measured: length alone gives AUROC 0.59 (time test), i.e. the matching largely removed the length shortcut.

## Calls at the fixed thresholds (frozen on validation negatives)
Learned arm, `flag` at the 99th percentile of validation non-toxins, `flag or unsure` at the 95th. Regrouped into the service's three applicability bands (`in` is the two highest test bands together):

| test | band | n | toxins | AUROC | AUPRC (prevalence) | flag recall [95%] | flag false-positive rate | flag-or-unsure recall | flag-or-unsure false-positive rate |
|---|---|---|---|---|---|---|---|---|---|
| time test | in | 309 | 58 | 0.990 [0.979, 0.998] | 0.961 (0.188) | 0.810 [0.658, 0.928] | 0.012 | 1.000 | 0.072 |
| time test | near | 808 | 78 | 0.974 [0.948, 0.992] | 0.848 (0.097) | 0.564 [0.417, 0.768] | 0.007 | 0.949 | 0.081 |
| time test | out | 5258 | 142 | 0.945 [0.927, 0.962] | 0.371 (0.027) | 0.331 [0.223, 0.463] | 0.013 | 0.739 | 0.085 |
| time test | all | 6375 | 278 | 0.961 [0.949, 0.973] | 0.612 (0.044) | 0.496 [0.399, 0.599] | 0.012 | 0.853 | 0.084 |
| cluster test | in | 917 | 45 | 0.991 [0.971, 0.999] | 0.828 (0.049) | 0.733 [0.492, 0.974] | 0.009 | 0.978 | 0.064 |
| cluster test | near | 3035 | 138 | 0.989 [0.974, 0.996] | 0.828 (0.045) | 0.739 [0.463, 0.892] | 0.005 | 0.920 | 0.025 |
| cluster test | out | 4598 | 219 | 0.985 [0.978, 0.992] | 0.819 (0.048) | 0.607 [0.504, 0.726] | 0.005 | 0.890 | 0.036 |
| cluster test | all | 8550 | 402 | 0.987 [0.979, 0.992] | 0.819 (0.047) | 0.667 [0.546, 0.775] | 0.006 | 0.910 | 0.035 |

Time test, counts: of 278 new toxins 138 are `flag`, 99 `unsure`, 41 `clear`; of 6097 natural non-toxins 74 are `flag` (1.2%), 438 `unsure` (7.2%), 17 `out_of_domain`. In the below-0.30 band: 47 of 142 toxins `flag`, 37 `clear`. The `unsure` threshold, set at 5% of the matched validation non-toxins, lets through 8.4% of the natural non-toxins of the time test: the matched validation sample is not a calibration of natural false-positive rates.

**Base rate.** A flag with recall 0.50 and false-positive rate 0.012 is right 65% of the time when 4.4% of the inputs are toxins (as in the time test), 30% of the time at a prevalence of 1%, 4% at 0.1% and under 1% at 0.01%. If most inputs are proteins that are not natural toxins (designed proteins, for example), most flags are false alarms; read a flag together with the nearest known toxin and its identity.

## By organism group (frozen threshold; counts)
Toxins are rarely from bacteria, plants or viruses in this data, and the time test has almost none; the cluster test has more.

| test | group | toxins | flagged | flag or unsure | non-toxins flagged (n) |
|---|---|---|---|---|---|
| time test | Bacteria | 4 | 0.75 | 1.00 | 0.014 (1541) |
| time test | Metazoa | 267 | 0.49 | 0.85 | 0.026 (1057) |
| time test | Viridiplantae | 7 | 0.57 | 0.71 | 0.000 (588) |
| cluster test | Archaea | 1 | 0.00 | 0.00 | 0.000 (405) |
| cluster test | Bacteria | 59 | 0.56 | 0.85 | 0.000 (3629) |
| cluster test | Metazoa | 294 | 0.78 | 0.97 | 0.014 (2718) |
| cluster test | Viridiplantae | 46 | 0.11 | 0.63 | 0.007 (685) |
| cluster test | Viruses | 2 | 1.00 | 1.00 | 0.004 (269) |

Plant toxins in the cluster test are flagged only 11% of the time (63% with `unsure`); bacterial and viral toxins are too few in the time test (4 and 0) to say anything.

## By length
AUROC of the learned arm, homology and baselines in length bins:

| test | length | n | toxins | learned arm | homology | taxonomy | composition forest | length only |
|---|---|---|---|---|---|---|---|---|
| time test | 36-50 | 39 | 16 | 0.927 | 0.818 | 0.976 | 0.842 | 0.341 |
| time test | 51-100 | 489 | 146 | 0.937 | 0.747 | 0.933 | 0.872 | 0.575 |
| time test | 101-200 | 946 | 63 | 0.939 | 0.721 | 0.927 | 0.842 | 0.474 |
| time test | 201-400 | 2432 | 35 | 0.945 | 0.725 | 0.868 | 0.810 | 0.497 |
| time test | 401-1000 | 2469 | 18 | 0.942 | 0.718 | 0.856 | 0.804 | 0.763 |
| cluster test | 36-50 | 462 | 26 | 0.983 | 0.825 | 1.000 | 0.952 | 0.574 |
| cluster test | 51-100 | 5049 | 225 | 0.992 | 0.799 | 0.990 | 0.961 | 0.645 |
| cluster test | 101-200 | 1707 | 52 | 0.984 | 0.813 | 0.972 | 0.879 | 0.476 |
| cluster test | 201-400 | 850 | 68 | 0.972 | 0.923 | 0.843 | 0.857 | 0.535 |
| cluster test | 401-1000 | 482 | 31 | 0.992 | 0.608 | 0.825 | 0.887 | 0.561 |

The learned arm holds its AUROC from 36 to 1000 residues; the toxins above 200 residues are few (35 and 18 in the time test), so those bins are rough.

## False positives on inputs with no toxin in them
Frozen thresholds, learned arm. `background`: 5000 random Swiss-Prot non-toxins not used in training: 0.3% flagged, 2.1% flagged or unsure, 0.2% out of domain. Probes that no toxin was used to build (300 each): uniform-random sequences 2.0% flagged, 27.3% flagged or unsure, 0.3% out of domain; composition-preserving shuffles of non-toxins 1.3% / 16.3% / 2.3%; synthetic helical heptad repeats (a stand-in for designed-like inputs, not real designs) 0.0% / 0.7% / 0.7%. **A false-positive measurement on 1,000 public designed proteins (PDB) is in the next section: a small, self-selected set, not a safety statement.**

## False positives on real designed proteins (public PDB set; added after the first release)
The question the model card could not answer before: **how often does the service call a de novo designed protein a toxin?** This is a measurement on a small, public, self-selected set. It is not a safety statement about any protein, and it says nothing about whether a designed toxic protein would be detected (the set contains none that we know of; the model's detection ability is measured only on natural toxins above).

**The set.** Public entries of the RCSB Protein Data Bank (queried 2026-12-01; endpoints and the two queries are in `results/designed_provenance.json` and `biotox/toxin/designed.py`): classification contains "DE NOVO PROTEIN" (2,141 entries) or keywords contain "de novo design" (252 entries), 2,182 entries in the union, 2,556 protein chains. Kept: chains whose source organism is "synthetic construct" (the designed chain, not its natural binding partner), 36-1000 residues, the 20 standard residues only, identical sequences once. Dropped: 781 chains of other organisms, 527 outside 36-1000 residues, 32 with non-standard residues, 216 identical sequences. Result: **1,000 distinct sequences in 539 clusters at 30% identity (744 at 90%)**. Entries were released from 2000 to 2026; 468 of the sequences are from 2023 or later. The sequences were not used in any training or selection step (the model was built from UniProt/Swiss-Prot only). Per-sequence results, without the sequences, are in `results/designed_scores.tsv`; the PDB entry and chain of every sequence are in it.

**Length of the set.** Minimum 36, quartiles 104 / 153 / 232, 95th percentile 372, maximum 950 residues. The bins of the table below show how many sequences each length range contributes; the 36-50 and the 401-1000 ranges are small (23 and 39 sequences).

**Scoring.** All 1,000 sequences were scored by the deployed service (ptox-toxin v2, registry `8e1bb9f4fc0f`, 2026-12-01) in requests of at most 8 sequences, one request at a time. Calls, bands and nearest toxins below are the service's own answers.

| call | sequences | share | natural non-toxins of the time test (for comparison) |
|---|---|---|---|
| flag | 8 | 0.8% | 1.2% |
| unsure | 109 | 10.9% | 7.2% |
| clear | 806 | 80.6% | 91.3% |
| out_of_domain | 77 | 7.7% | 0.28% |

The 5,000 random Swiss-Prot non-toxins of the background set were flagged 0.3%, flagged or unsure 2.1%, out of domain 0.2%.

Reading of the table. (1) **Flags are rare** (0.8%, below the 1.2% of natural non-toxins), but see (4) for what the out-of-domain guard hides. (2) `unsure` is more common than for natural non-toxins (10.9% against 7.2%). (3) **7.7% of the designs are `out_of_domain`**, against 0.28% of natural non-toxins: designed proteins are further from the training sequences in embedding space, which is what that call is for. (4) `out_of_domain` hides scores: without it, 22 sequences (2.2%) would have a score of at least 0.99 (the flag threshold) and 162 (16.2%) at least 0.95, against about 1% and 5% for the validation non-toxins that define the scale (and 1.2% and 8.4% for the natural non-toxins of the time test). In plain words: **at the flag threshold the designs score about twice as often as natural non-toxins, and the guard moves about two thirds of those into `out_of_domain`.**

Score distribution (the score is the share of out-of-fold natural non-toxins that score lower, so 0.5 would be the median of natural non-toxins): quantiles of the 1,000 designs p5 0.412, p25 0.669, median 0.840, p75 0.923, p90 0.963, p95 0.976, p99 0.994, maximum 0.999. Designs sit higher than natural non-toxins in the middle of the distribution (median 0.84); the top tail is close to the natural one (p99 0.994). The histogram over score ranges 0-0.5 / 0.5-0.8 / 0.8-0.9 / 0.9-0.95 / 0.95-0.99 / 0.99-1: 91, 328, 245, 174, 140, 22. Counting each 30%-identity cluster once (by its representative) gives the same picture: median 0.817.

By cluster: of 539 clusters at 30% identity, 7 contain a flagged sequence, 73 an `unsure` one (and none flagged), 31 an `out_of_domain` one and 428 are `clear` throughout. Variants of one design are therefore not what drives the counts.

**How many are inside the training data's reach** (`applicability`, identity x coverage of the nearest training sequence): `in` 23, `near` 137, `out` 840. Nearly all designs are `out`: the model does not "know" them, and the learned arm is the only thing that speaks. The call by band:

| band | sequences | flag | unsure | clear | out_of_domain |
|---|---|---|---|---|---|
| in | 23 | 1 | 1 | 20 | 1 |
| near | 137 | 0 | 13 | 109 | 15 |
| out | 840 | 7 | 95 | 677 | 61 |

Only 9 of the 1,000 designs have any hit among the 5,509 known toxins at all, and only 2 at identity x coverage of 0.30 or more.

**By length** (calls of the service):

| length (aa) | sequences | flag | unsure | clear | out_of_domain |
|---|---|---|---|---|---|
| 36-50 | 23 | 3 (13.0%) | 7 (30.4%) | 12 (52.2%) | 1 (4.3%) |
| 51-100 | 207 | 0 (0.0%) | 9 (4.3%) | 195 (94.2%) | 3 (1.4%) |
| 101-200 | 434 | 3 (0.7%) | 40 (9.2%) | 359 (82.7%) | 32 (7.4%) |
| 201-400 | 297 | 1 (0.3%) | 41 (13.8%) | 216 (72.7%) | 39 (13.1%) |
| 401-1000 | 39 | 1 (2.6%) | 12 (30.8%) | 24 (61.5%) | 2 (5.1%) |

**The 8 flagged sequences** (every one is a public PDB entry):

| PDB entry | length | description in the PDB | score | applicability band (identity) | nearest known toxin (identity x coverage, family) |
|---|---|---|---|---|---|
| 5HHD | 102 | D-Vascular endothelial growth factor | 0.9929 | in (0.95) | P0DW97 (0.50, Toxin) |
| 5KB0 | 36 | Pb(II)Zn(II)(GRAND Coil Ser-L16CL30H)3+ | 0.9932 | out (0.00) | none |
| 5W9F | 41 | De novo mini protein gHEEE_02 | 0.9977 | out (0.00) | none |
| 6VFK | 789 | BG505-SOSIP-T33_dn10A | 0.9967 | out (0.05) | none |
| 8P4Y | 201 | Protein origami triangle | 0.9918 | out (0.00) | none |
| 8EOV | 146 | C2HR1_4r | 0.9960 | out (0.00) | none |
| 9SOM | 45 | Designed coiled coil with two distinct Terbium sites | 0.9906 | out (0.00) | none |
| 9YOX | 187 | Gawi_09 WT apo | 0.9904 | out (0.00) | none |

Seven of the eight flags have no known toxin anywhere near them (no hit, or identity x coverage below 0.30): they come from the learned arm alone. The eighth, 5HHD chain 3, is not a design: the entry is a heterochiral complex of a designed D-protein antagonist with its target, chemically synthesised D-VEGF-A, and the PDB gives the target the "synthetic construct" source too. Its nearest known toxin is a snake-venom VEGF (P0DW97, 0.50): the similarity is real, and it is a natural growth factor, so this flag is not a false alarm about a design. A flag of a 36- or 45-residue coiled-coil peptide (5KB0, 9SOM) and of a 41-residue mini protein (5W9F) shows that very short designs are the weakest case: of the 23 designs of 36-50 residues, 3 are flagged and 7 more `unsure`.

**Reading, honestly.** (a) On public designed proteins that people were able to express and solve, the flag is not common (0.8%) and mostly not backed by similarity to a toxin, which is how a user should read it: "scores like toxins do in the training data, no known toxin is close". (b) The result does not transfer to designs in general: the set is made of designs that were published with a structure, so failures, unfolded designs, sequences made by protein language models that were never deposited, and designs not yet in the PDB are not in it; designs that are meant to bind or mimic a toxin family were not looked for and may behave differently. (c) 1,000 sequences, 539 independent clusters: an interval around 0.8% is wide (about 0.4% to 1.6% for 8 of 1,000 if the sequences were independent, and wider than that because they are not). (d) Designs score higher on this scale than the natural non-toxins that define it; we did not find out why (composition, length, repeat structure or a feature that stands in for taxonomy are all possible) and do not claim to. The `out_of_domain` call is the model saying it has little to go on. (e) It measures false alarms only. A `clear` or an `out_of_domain` on a design is never evidence that the design is safe, and this model must not be the only check.

## Short peptides (up to 35 residues) and the handover to ToxinPred 3.0
The model was trained on 36 to 1000 residues. ToxinPred 3.0 (Raghava lab, GPL-3.0; run unmodified as a separate service) was scored on the same sequences: peptides of 10-35 residues created from 2023-01-01 (30 toxins, 64 non-toxins; each sequence is its own cluster) and the 36-200 residue part of the time test. The comparison is a secondary analysis fixed in the protocol; ToxinPred 3.0's own training data were not inspected, and the first row is small.

| set | n | toxins | AUROC, this model | AUROC, ToxinPred 3.0 | difference [95%] | this model: flag recall (false-positive rate) | ToxinPred 3.0 default call: recall (false-positive rate) |
|---|---|---|---|---|---|---|---|
| peptides 10-35 aa, created from 2023-01-01 (reviewed, deduplicated) | 94 | 30 | 0.702 [0.562, 0.830] | 0.839 [0.743, 0.921] | -0.138 [-0.310, +0.023] | 0.10 (0.00) | 0.93 (0.61) |
| time test 36-50 aa | 39 | 16 | 0.927 [0.819, 1.000] | 0.834 [0.558, 0.970] | +0.092 [-0.061, +0.407] | 0.44 (0.04) | 0.81 (0.30) |
| time test 51-100 aa | 489 | 146 | 0.937 [0.887, 0.973] | 0.758 [0.627, 0.874] | +0.179 [+0.087, +0.277] | 0.60 (0.03) | 0.71 (0.29) |
| time test 101-200 aa | 946 | 63 | 0.939 [0.906, 0.967] | 0.800 [0.707, 0.880] | +0.140 [+0.071, +0.221] | 0.43 (0.02) | 0.68 (0.20) |
| time test 36-100 aa | 528 | 162 | 0.935 [0.891, 0.971] | 0.768 [0.650, 0.871] | +0.167 [+0.085, +0.262] | 0.58 (0.03) | 0.72 (0.29) |

Reading: up to 35 residues ToxinPred 3.0 has the higher AUROC (the interval of the difference includes 0 with 94 peptides) and this model is outside its training range, so ToxinPred 3.0 stays there. From 51 residues this model is higher with an interval that excludes 0. At 36-50 residues the point estimate favours this model but only 16 toxins are involved. A handover at 36 residues (ToxinPred 3.0 up to 35, this model from 36) is the choice the data support; showing both for 36-50 is the cautious one. ToxinPred 3.0's default call has a high false-positive rate on these sets (20% to 61%).

## Limits and risks
* The label is "annotated as a toxin in Swiss-Prot". A toxin family nobody annotated, a protein that is harmful through a mechanism unlike natural toxins, or a designed protein unlike any natural sequence is invisible or unmeasured.
* Benchmark inflation: most published toxin predictors are scored on Swiss-Prot-like sets where taxonomy alone gives AUROC above 0.9. Read any such number next to a taxonomy baseline.
* 91% of the toxins are animal venom proteins; plant, bacterial and viral toxins are few and less well covered (plant toxins: see the table above).
* Labels are those of release 2026_04 for all entries; the training side has hindsight on old entries that were annotated later.
* The matched negatives are not natural prevalence; the thresholds are held-out percentiles of that sample.
* Only 278 toxins in the time test, 142 of them in the lowest band: intervals are wide, and per-family results are not available.
* The nearest-toxin report is a fact about similarity, not a statement about function. Identity below 30% is not a meaningful relationship.
* Designed proteins: the false-positive measurement is on 1,000 public PDB designs (539 clusters), flags 0.8% and 7.7% out of domain; it is a self-selected set (designs that were solved and published), it measures false alarms only, and the higher `unsure` rate (10.9% against 7.2% for natural non-toxins) and the 22 designs hidden behind `out_of_domain` with a score of at least 0.99 are part of the result.
* Dual use: a toxin-likeness score could in principle be used to tune a sequence against a screen. The service that wraps this model returns no guidance on changing sequences; consider the same for yours.
* No claim of rank or superiority over any other tool is made; the comparison with ToxinPred 3.0 is the one above.

## Reproduce
```bash
pip install -e ".[esm,test]"
python -m biotox.toxin.pipeline build-data --raw swissprot_reviewed.tsv.gz --out DATA     # needs the same UniProt release to match
python -m biotox.toxin.pipeline split  --data DATA --work WORK --mmseqs mmseqs
python -m biotox.toxin.pipeline embed  --data DATA --work WORK                            # GPU recommended
python -m biotox.toxin.experiment validate --data DATA --work WORK                       # selection on validation only
python -m biotox.toxin.experiment final    --data DATA --work WORK                       # the once-only test
python -m biotox.toxin.deploy --data DATA --work WORK --out weights/toxin-0.1 --mmseqs mmseqs
python -m biotox.toxin score --model weights/toxin-0.1 --seq MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV
```
`pytest -q` runs the CPU tests (no GPU, no download). `tests/test_toxin_fidelity.py` compares this code with a running service (see its docstring; it needs the service and its token, so it is skipped by default). The weights in `weights/toxin-0.1` were produced by exactly these commands on one GPU pod on 2026-12-01; the logs of the validation and test runs are in `results/`.
