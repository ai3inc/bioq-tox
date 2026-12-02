## Overview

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

## Sensitivity: the brief's own baseline list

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

## By novelty band

#### carcinogenicity_cpdb: held-out AUROC by novelty band (max Tanimoto of the compound to its training part), mean of 3 repeats

| band | compounds (positives) | model | nn | alerts_generic | alerts_own | mw_logp | physchem12 |
|---|---|---|---|---|---|---|---|
| all | 1086 (952) | 0.636 | 0.649 | 0.557 | 0.578 | 0.589 | 0.634 |
| <0.4 | 424 (348) | 0.619 | 0.572 | 0.554 | 0.560 | 0.538 | 0.596 |
| 0.4-0.6 | 641 (583) | 0.612 | 0.620 | 0.531 | 0.559 | 0.589 | 0.643 |
| 0.6-0.8 | 21 (20) | 0.436 | 0.861 | 0.607 | 0.514 | 0.559 | 0.143 |
| >=0.8 | 0 (0) | - | - | - | - | - | - |

Model in detail (prevalence-matched threshold for MCC / balanced accuracy):

| band | AUROC | 95% CI | AUPRC | MCC | balanced accuracy |
|---|---|---|---|---|---|
| all | 0.636 | 0.591 to 0.676 | 0.921 | 0.132 | 0.566 |
| <0.4 | 0.619 | 0.563 to 0.677 | 0.882 | 0.100 | 0.543 |
| 0.4-0.6 | 0.612 | 0.546 to 0.672 | 0.937 | 0.098 | 0.556 |
| 0.6-0.8 | 0.436 | 0.311 to 0.538 | 0.946 | -0.084 | 0.436 |
| >=0.8 | - | - | - | - | - |

Calibration (cross-fitted Platt): Brier 0.106 against 0.108 for the base rate alone. Random-split reference AUROC (same family): 0.685.
Calls: flag at p >= 0.929 (share of compounds 0.172, precision 0.927 against a base rate of 0.877); clear at p <= 0.811 (share 0.115, negative predictive value 0.239).

Source split: trained on this table, tested on neoplastic_toxref.tsv (321 compounds not in the training set, 165 positive): AUROC 0.557 (nearest-neighbour baseline 0.536); by band: <0.4 n=238 AUROC 0.558; 0.4-0.6 n=62 AUROC 0.629; 0.6-0.8 n=18 AUROC 0.463; >=0.8 n=3 AUROC -

#### cytotox_hepg2: held-out AUROC by novelty band (max Tanimoto of the compound to its training part), mean of 3 repeats

| band | compounds (positives) | model | nn | alerts_generic | mw_logp | physchem12 |
|---|---|---|---|---|---|---|
| all | 6502 (693) | 0.840 | 0.743 | 0.515 | 0.761 | 0.802 |
| <0.4 | 1364 (201) | 0.816 | 0.686 | 0.543 | 0.768 | 0.789 |
| 0.4-0.6 | 4242 (419) | 0.838 | 0.746 | 0.508 | 0.765 | 0.805 |
| 0.6-0.8 | 794 (61) | 0.855 | 0.792 | 0.510 | 0.702 | 0.779 |
| >=0.8 | 103 (12) | 0.955 | 0.765 | 0.489 | 0.655 | 0.813 |

Model in detail (prevalence-matched threshold for MCC / balanced accuracy):

| band | AUROC | 95% CI | AUPRC | MCC | balanced accuracy |
|---|---|---|---|---|---|
| all | 0.840 | 0.822 to 0.856 | 0.489 | 0.427 | 0.714 |
| <0.4 | 0.816 | 0.788 to 0.845 | 0.473 | 0.393 | 0.671 |
| 0.4-0.6 | 0.838 | 0.814 to 0.858 | 0.478 | 0.416 | 0.715 |
| 0.6-0.8 | 0.855 | 0.793 to 0.902 | 0.572 | 0.429 | 0.748 |
| >=0.8 | 0.955 | 0.899 to 0.990 | 0.734 | 0.593 | 0.786 |

Calibration (cross-fitted Platt): Brier 0.072 against 0.095 for the base rate alone. Random-split reference AUROC (same family): 0.857.
Calls: flag at p >= 0.218 (share of compounds 0.150, precision 0.404 against a base rate of 0.107); clear at p <= 0.041 (share 0.466, negative predictive value 0.977).

#### dev_fetal: held-out AUROC by novelty band (max Tanimoto of the compound to its training part), mean of 3 repeats

| band | compounds (positives) | model | nn | alerts_generic | mw_logp | physchem12 |
|---|---|---|---|---|---|---|
| all | 535 (144) | 0.622 | 0.650 | 0.556 | 0.491 | 0.618 |
| <0.4 | 320 (85) | 0.602 | 0.644 | 0.554 | 0.488 | 0.592 |
| 0.4-0.6 | 207 (56) | 0.638 | 0.665 | 0.567 | 0.498 | 0.651 |
| 0.6-0.8 | 8 (3) | 0.969 | 0.967 | 0.535 | 0.359 | 0.893 |
| >=0.8 | 0 (0) | - | - | - | - | - |

Model in detail (prevalence-matched threshold for MCC / balanced accuracy):

| band | AUROC | 95% CI | AUPRC | MCC | balanced accuracy |
|---|---|---|---|---|---|
| all | 0.622 | 0.573 to 0.672 | 0.385 | 0.183 | 0.591 |
| <0.4 | 0.602 | 0.538 to 0.662 | 0.378 | 0.212 | 0.607 |
| 0.4-0.6 | 0.638 | 0.571 to 0.706 | 0.390 | 0.126 | 0.563 |
| 0.6-0.8 | 0.969 | 0.833 to 1.000 | 0.951 | 0.521 | 0.729 |
| >=0.8 | - | - | - | - | - |

Calibration (cross-fitted Platt): Brier 0.192 against 0.197 for the base rate alone. Random-split reference AUROC (same family): 0.643.
Calls: flag at p >= 0.354 (share of compounds 0.125, precision 0.413 against a base rate of 0.269); clear at p <= 0.151 (share 0.118, negative predictive value 0.768).

#### haematology: held-out AUROC by novelty band (max Tanimoto of the compound to its training part), mean of 3 repeats

| band | compounds (positives) | model | nn | alerts_generic | mw_logp | physchem12 |
|---|---|---|---|---|---|---|
| all | 726 (285) | 0.686 | 0.621 | 0.545 | 0.614 | 0.646 |
| <0.4 | 388 (156) | 0.662 | 0.606 | 0.534 | 0.589 | 0.629 |
| 0.4-0.6 | 327 (126) | 0.711 | 0.639 | 0.555 | 0.648 | 0.668 |
| 0.6-0.8 | 11 (3) | 0.694 | 0.695 | 0.481 | 0.339 | 0.432 |
| >=0.8 | 0 (0) | - | - | - | - | - |

Model in detail (prevalence-matched threshold for MCC / balanced accuracy):

| band | AUROC | 95% CI | AUPRC | MCC | balanced accuracy |
|---|---|---|---|---|---|
| all | 0.686 | 0.650 to 0.724 | 0.560 | 0.253 | 0.626 |
| <0.4 | 0.662 | 0.612 to 0.712 | 0.574 | 0.237 | 0.618 |
| 0.4-0.6 | 0.711 | 0.659 to 0.763 | 0.556 | 0.272 | 0.637 |
| 0.6-0.8 | 0.694 | 0.400 to 1.000 | 0.443 | 0.167 | 0.572 |
| >=0.8 | - | - | - | - | - |

Calibration (cross-fitted Platt): Brier 0.216 against 0.238 for the base rate alone. Random-split reference AUROC (same family): 0.686.
Calls: flag at p >= 0.555 (share of compounds 0.162, precision 0.623 against a base rate of 0.393); clear at p <= 0.249 (share 0.201, negative predictive value 0.803).

#### kidney: held-out AUROC by novelty band (max Tanimoto of the compound to its training part), mean of 3 repeats

| band | compounds (positives) | model | nn | alerts_generic | mw_logp | physchem12 |
|---|---|---|---|---|---|---|
| all | 730 (296) | 0.647 | 0.563 | 0.539 | 0.608 | 0.652 |
| <0.4 | 389 (161) | 0.666 | 0.584 | 0.546 | 0.596 | 0.674 |
| 0.4-0.6 | 331 (131) | 0.627 | 0.553 | 0.520 | 0.624 | 0.628 |
| 0.6-0.8 | 10 (4) | 0.503 | 0.461 | 0.778 | 0.637 | 0.558 |
| >=0.8 | 0 (0) | - | - | - | - | - |

Model in detail (prevalence-matched threshold for MCC / balanced accuracy):

| band | AUROC | 95% CI | AUPRC | MCC | balanced accuracy |
|---|---|---|---|---|---|
| all | 0.647 | 0.610 to 0.680 | 0.530 | 0.214 | 0.607 |
| <0.4 | 0.666 | 0.618 to 0.715 | 0.576 | 0.239 | 0.619 |
| 0.4-0.6 | 0.627 | 0.572 to 0.679 | 0.496 | 0.197 | 0.599 |
| 0.6-0.8 | 0.503 | 0.111 to 1.000 | 0.495 | 0.233 | 0.622 |
| >=0.8 | - | - | - | - | - |

Calibration (cross-fitted Platt): Brier 0.230 against 0.241 for the base rate alone. Random-split reference AUROC (same family): 0.671.
Calls: flag at p >= 0.533 (share of compounds 0.134, precision 0.554 against a base rate of 0.406); clear at p <= 0.291 (share 0.170, negative predictive value 0.761).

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

#### nervous_system: held-out AUROC by novelty band (max Tanimoto of the compound to its training part), mean of 3 repeats

| band | compounds (positives) | model | nn | alerts_generic | mw_logp | physchem12 |
|---|---|---|---|---|---|---|
| all | 667 (118) | 0.657 | 0.634 | 0.539 | 0.574 | 0.605 |
| <0.4 | 350 (66) | 0.654 | 0.588 | 0.543 | 0.536 | 0.565 |
| 0.4-0.6 | 309 (50) | 0.658 | 0.697 | 0.535 | 0.634 | 0.654 |
| 0.6-0.8 | 8 (3) | 0.574 | 0.674 | 0.694 | 0.281 | 0.465 |
| >=0.8 | 0 (0) | - | - | - | - | - |

Model in detail (prevalence-matched threshold for MCC / balanced accuracy):

| band | AUROC | 95% CI | AUPRC | MCC | balanced accuracy |
|---|---|---|---|---|---|
| all | 0.657 | 0.609 to 0.704 | 0.315 | 0.214 | 0.607 |
| <0.4 | 0.654 | 0.587 to 0.713 | 0.346 | 0.213 | 0.604 |
| 0.4-0.6 | 0.658 | 0.587 to 0.733 | 0.303 | 0.199 | 0.603 |
| 0.6-0.8 | 0.574 | 0.310 to 0.943 | 0.506 | -0.149 | 0.439 |
| >=0.8 | - | - | - | - | - |

Calibration (cross-fitted Platt): Brier 0.141 against 0.146 for the base rate alone. Random-split reference AUROC (same family): 0.683.
Calls: flag at p >= 0.268 (share of compounds 0.124, precision 0.337 against a base rate of 0.177); clear at p <= 0.082 (share 0.167, negative predictive value 0.892).

#### repro_performance: held-out AUROC by novelty band (max Tanimoto of the compound to its training part), mean of 3 repeats

| band | compounds (positives) | model | nn | alerts_generic | mw_logp | physchem12 |
|---|---|---|---|---|---|---|
| all | 686 (235) | 0.686 | 0.633 | 0.585 | 0.598 | 0.646 |
| <0.4 | 380 (137) | 0.653 | 0.578 | 0.574 | 0.592 | 0.633 |
| 0.4-0.6 | 296 (97) | 0.722 | 0.678 | 0.588 | 0.610 | 0.662 |
| 0.6-0.8 | 10 (1) | 0.477 | 0.444 | 0.700 | 0.528 | 0.207 |
| >=0.8 | 0 (0) | - | - | - | - | - |

Model in detail (prevalence-matched threshold for MCC / balanced accuracy):

| band | AUROC | 95% CI | AUPRC | MCC | balanced accuracy |
|---|---|---|---|---|---|
| all | 0.686 | 0.644 to 0.727 | 0.542 | 0.251 | 0.626 |
| <0.4 | 0.653 | 0.602 to 0.701 | 0.532 | 0.208 | 0.603 |
| 0.4-0.6 | 0.722 | 0.659 to 0.788 | 0.567 | 0.312 | 0.658 |
| 0.6-0.8 | 0.477 | 0.000 to 1.000 | 0.247 | 0.156 | 0.599 |
| >=0.8 | - | - | - | - | - |

Calibration (cross-fitted Platt): Brier 0.203 against 0.225 for the base rate alone. Random-split reference AUROC (same family): 0.690.
Calls: flag at p >= 0.482 (share of compounds 0.172, precision 0.617 against a base rate of 0.343); clear at p <= 0.211 (share 0.210, negative predictive value 0.836).

#### thyroid_axis_in_vitro: held-out AUROC by novelty band (max Tanimoto of the compound to its training part), mean of 3 repeats

| band | compounds (positives) | model | nn | alerts_generic | mw_logp | physchem12 |
|---|---|---|---|---|---|---|
| all | 6648 (747) | 0.835 | 0.716 | 0.546 | 0.780 | 0.806 |
| <0.4 | 1374 (199) | 0.786 | 0.686 | 0.509 | 0.752 | 0.769 |
| 0.4-0.6 | 4322 (476) | 0.841 | 0.708 | 0.567 | 0.792 | 0.815 |
| 0.6-0.8 | 850 (67) | 0.853 | 0.715 | 0.546 | 0.752 | 0.803 |
| >=0.8 | 102 (4) | 0.920 | 0.956 | 0.616 | 0.680 | 0.820 |

Model in detail (prevalence-matched threshold for MCC / balanced accuracy):

| band | AUROC | 95% CI | AUPRC | MCC | balanced accuracy |
|---|---|---|---|---|---|
| all | 0.835 | 0.818 to 0.849 | 0.412 | 0.345 | 0.673 |
| <0.4 | 0.786 | 0.756 to 0.814 | 0.364 | 0.253 | 0.613 |
| 0.4-0.6 | 0.841 | 0.823 to 0.859 | 0.425 | 0.341 | 0.672 |
| 0.6-0.8 | 0.853 | 0.808 to 0.899 | 0.441 | 0.431 | 0.752 |
| >=0.8 | 0.920 | 0.770 to 1.000 | 0.686 | 0.381 | 0.797 |

Calibration (cross-fitted Platt): Brier 0.081 against 0.100 for the base rate alone. Random-split reference AUROC (same family): 0.857.
Calls: flag at p >= 0.253 (share of compounds 0.143, precision 0.378 against a base rate of 0.112); clear at p <= 0.056 (share 0.500, negative predictive value 0.977).

#### thyroid_in_vivo: held-out AUROC by novelty band (max Tanimoto of the compound to its training part), mean of 3 repeats

| band | compounds (positives) | model | nn | alerts_generic | mw_logp | physchem12 |
|---|---|---|---|---|---|---|
| all | 665 (133) | 0.608 | 0.552 | 0.525 | 0.602 | 0.624 |
| <0.4 | 348 (74) | 0.592 | 0.555 | 0.464 | 0.595 | 0.599 |
| 0.4-0.6 | 310 (58) | 0.628 | 0.559 | 0.597 | 0.617 | 0.657 |
| 0.6-0.8 | 7 (1) | 0.413 | 0.345 | 0.431 | 0.234 | 0.373 |
| >=0.8 | 0 (0) | - | - | - | - | - |

Model in detail (prevalence-matched threshold for MCC / balanced accuracy):

| band | AUROC | 95% CI | AUPRC | MCC | balanced accuracy |
|---|---|---|---|---|---|
| all | 0.608 | 0.561 to 0.651 | 0.286 | 0.126 | 0.563 |
| <0.4 | 0.592 | 0.538 to 0.643 | 0.314 | 0.117 | 0.557 |
| 0.4-0.6 | 0.628 | 0.554 to 0.698 | 0.280 | 0.144 | 0.574 |
| 0.6-0.8 | 0.413 | 0.248 to 0.775 | 0.261 | -0.212 | 0.383 |
| >=0.8 | - | - | - | - | - |

Calibration (cross-fitted Platt): Brier 0.159 against 0.160 for the base rate alone. Random-split reference AUROC (same family): 0.651.
Calls: flag at p >= 0.258 (share of compounds 0.119, precision 0.328 against a base rate of 0.200); clear at p <= 0.108 (share 0.127, negative predictive value 0.842).
