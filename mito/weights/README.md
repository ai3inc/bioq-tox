# BioQ-Mito weights (released 2026-12-02)

`mito_membrane_potential/` holds the weights of BioQ-Mito, the model that runs behind the BioQ toxicity check (the BioQ service uses these same files):

| file | what it is |
|---|---|
| `model.txt` | the LightGBM forest, as text (no pickle) |
| `arrays.npz` | descriptor medians and spreads, and the packed fingerprints of the 5,828 training compounds (no structures, no labels) used to report the nearest-neighbour similarity |
| `meta.json` | thresholds, calibration constants, library versions, SHA-256 of the two files, six canary compounds with their probabilities |
| `SHA256SUMS` | hashes of the three files |

**Load and score** (needs RDKit and LightGBM: `pip install -e ".[serve]"` in `mito/`):

```python
from stox_own import chem, predict
b = predict.Bundle("weights/mito_membrane_potential")
mol, canon, ik = chem.standardise("CC(=O)Oc1ccccc1C(=O)O")
C, B, D = chem.featurise([mol], b.names)
p = b.calibrate(b.raw(C, D))[0]          # calibrated probability of a screening hit
sim = b.max_tanimoto(B[0])               # nearest training compound; read p together with it
```

`tests/test_released_weights.py` checks the hashes and reproduces the stored canary probabilities.

**What this is, and on what terms.** The model was fitted on the Tox21 screening depositions in PubChem BioAssay (NCATS and the Tox21 consortium, a US federal
collaboration; AID 720637, HepG2 mitochondrial membrane potential). Those depositions carry no licence text that we could find. NCBI states that it places no
restrictions on the use or distribution of the data, and also that original submitters may hold rights it cannot speak for (see `../DATA_PROVENANCE.md`).
AI3 Inc. decided to release the weights on that basis, with attribution (see `../NOTICE`), without a written confirmation from NCATS. If NCATS or a data submitter objects,
the weights will be removed. The code, the label rules, the evaluation and the exact commands that reproduce the model are in the parent folder, so the model can also be rebuilt from the public data.

A probability here is a screening signal for a cell assay, not a statement about harm to people. Read `../MODEL_CARD.md` (section 4) before using it.
