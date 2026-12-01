# Fidelity: this code against the running service (0.1 release)

`tests/test_toxin_fidelity.py` needs a running service, its token and a local copy of the pinned ESM-2 files, so it is skipped in a plain `pytest` run.

How the 0.1 release was checked (2026-12-01):
1. In a throw-away GPU-less step on a pod (no secrets): `ToxinModel('weights/toxin-0.1')` with the CPU float32 embedder and MMseqs2 20-ae60e scored 13 sequences (10 reference toxins taken at every 40th record of `weights/toxin-0.1-reference_toxins.fasta`, and three random sequences of 40, 120 and 300 residues, numpy seed 5). The answers were written to JSON.
2. The same 13 sequences were sent to the deployed `ptox-toxin` service (4 per request) from a laptop with the service token.
3. Compared: call, nearest toxin accession, applicability band (must be equal) and score (must differ by less than 1e-3). Result: see the end of this file.

Separately, on the pod, the CPU float32 embeddings and the GPU float32 embeddings used to train the model differ by at most 5e-6 (relative 6e-7) on 11 test sequences.
