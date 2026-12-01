# Data provenance

## The released weights (`models/biotox-dbaasp-v1`): DBAASP only

Everything the released model was fitted, referenced or chosen on comes from one source.

| Source | What it gives | Terms |
|---|---|---|
| DBAASP (https://dbaasp.org) | hemolysis and cytotoxicity measurements, and the sequences used as the label-free reference population | Its Terms & Conditions (Data Access Policy, read 2026-12-01): DBAASP data "may be accessed, downloaded, copied, used, adapted, and redistributed without restriction"; users must acknowledge DBAASP as the source in publications, presentations, datasets, software and other public materials that use its data, and are asked to cite Pirtskhalava M. et al., *Nucleic Acids Res.* 49, D288 (2021), doi:10.1093/nar/gkaa991. No accuracy guarantee. The acknowledgement is in [NOTICE](NOTICE). |

Nothing from Hemolytik 2, HemoPI 2, TIGER or any other set was used: not for training, not for the reference population, not for any threshold or hyper-parameter, not for evaluation. Evaluation used DBAASP itself (held-out clusters, cross-validation) and QMAP, a benchmark that is itself built from DBAASP records (aggregate numbers only are reported; no QMAP data is redistributed).

### Exact training data

DBAASP peptide records in a file harvested by our research tree on 2026-11-27 (it was not re-downloaded for this release): 14,221 records (file sha256 `c087a709b5039c1e7a80ed7e5fb53cbae81d04032d3526a8194f84f70af85e3a`). **No DBAASP data is in this repository**: download it yourself and run `biotox prepare-dbaasp` (the rule is `biotox/data_dbaasp.py`, tested on synthetic records).

* *Hemolysis table:* human-erythrocyte activities that state a 50% lysis (a stated 45-55% value, or the 50-60% group when no value is stated; inequalities such as ">50%" dropped); units µM, nM, mM, µg/ml converted to µM (µg/ml with the peptide's own mass, µM = µg/ml × 1000 / M; any other or missing unit drops the measurement); sequences of the 20 standard residues, 5-120 long; per-sequence median; label 1 if the median is ≤ 100 µM; weight min(n, 4). Result: **2,035 peptides, 694 positive** (209 with ≥ 2 measurements), sha256 of the TSV `80961f069ca61ac5cb881d4cbd8797817fb47b2858f4b9e304ab8d2263b139d1`.
* *Reference population (label-free, for the quantile grids and the flag threshold):* the 7,519 other distinct valid DBAASP sequences of 5-200 residues that are not hemolysis training rows (sha256 `3486fc90ca60862b78cd38491276833bf321dd91c4bd0ccc6bb8192433a09096`).
* *Cytotoxicity table (experimental head):* activities on human nucleated cells that state a 50% effect (IC50, CC50, LC50, "50% cell death", "50% cytotoxicity", "50% killing"; EC50, LD50, ED50, LC90, IC90, MEC, degranulation and inhibition percentages are not used); same units, median and weight, 100 µM cut. **1,485 peptides, 719 positive** (sha256 `bfbdac9c85c9996561ff342cbdb72350bec85c6099f0cf6f1d48bedf7a2e8216`).
* *ESM-2 650M* (MIT licence), `facebook/esm2_t33_650M_UR50D` revision `08e4846e537177426273712802403f7ba8261b6c`, `model.safetensors` sha256 `a08adabb949fa67ad3c14b509d04fd60368b35007b0095e3358f81200c4f4db0` (matches the Hugging Face LFS hash), used only to embed sequences.

The rule is the corrected one: an earlier DBAASP-derived label set read µg/ml values 1,000× too large (a conversion fault found and measured performance-neutral); `to_uM` is covered by a test that pins the factor.

### What a derived model inherits

A model's weights are a derivative of its training data. DBAASP's stated terms (no restriction, attribution required for software and data) allow releasing the weights under Apache-2.0 with the attribution in NOTICE. We read the terms page on 2026-12-01; they name no licence (no Creative Commons or other identifier) and do not mention trained models specifically, so the permission rests on that policy text. ESM-2 is MIT-licensed; its attribution is in NOTICE.

## The service's model (not released)

The BioQ service's model was fitted on a pool. The sources and what we know of their terms (December 2026, our reading):

| Source | What it gives | Terms as we read them |
|---|---|---|
| DBAASP | HC50 and cytotoxicity measurements | As above. |
| Hemolytik 2 | hemolytic activity records | **Two statements that conflict**: CC BY 4.0 in one place, GPL-3.0-only in another. Written confirmation from the authors is pending. |
| HemoPI 2 (cross-validation set) | labelled hemolytic / non-hemolytic peptides | Data terms not stated; the software is GPL-3.0. Written confirmation from the authors is pending. |
| TIGER and other third-party sets | extra labelled peptides | Used for evaluation and pooling; terms to be confirmed per set. |

Until the providers whose terms are unclear or conflicting confirm that a derived model may be released under Apache-2.0, the service's weights stay private. That is why the released weights are a separate, DBAASP-only model.
