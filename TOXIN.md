# BioQ-Toxin: protein toxin-likeness (`biotox.toxin`)

Called `ptox-toxin` in the BioQ service and "BioTox-Toxin" in 0.3.x; the Python module keeps the name `biotox.toxin`.

A second model in the same package: **does a protein of 36 to 1000 residues look like a known natural toxin?** (UniProtKB/Swiss-Prot keyword KW-0800, CC BY 4.0.) A homology arm (MMseqs2 best hit to a known toxin) and a learned arm (ESM-2 650M embedding, logistic regression), trained, tested and documented by novelty band, with the trained arrays (`weights/toxin-0.1/`, plain `.npz`, 11 MB) and the reference toxin FASTA with UniProt accessions.

* Read first: [MODEL_CARD_TOXIN.md](MODEL_CARD_TOXIN.md) (results by identity band on a time test and a cluster test, next to taxonomy-only, composition, length and homology baselines; including the finding that a taxonomy-only baseline is as high as the learned arm on the time test), [DATA_PROVENANCE_TOXIN.md](DATA_PROVENANCE_TOXIN.md), and the protocol written before the first score: [docs/TOXIN_PREREGISTRATION.md](docs/TOXIN_PREREGISTRATION.md).
* It is a screening signal. `clear` is not "safe", `flag` is not "toxic". It has not been measured on designed proteins.
* Score a sequence (needs MMseqs2 on PATH, which is GPL-3.0 and not included, and `pip install -e ".[esm]"`):

```bash
python -m biotox.toxin score --model weights/toxin-0.1 --seq MKTAYIAKQRQISFVKSHFSRQLEERLGLIEVQAPILSRVGDGTQDNLSGAEKAVQVKVKALPDAQFEVV
```

* Rebuild everything (data, clusters, folds, embeddings, validation, the once-only test, deployment fit): the commands are at the end of the model card.
