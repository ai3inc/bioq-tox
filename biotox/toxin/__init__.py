"""Protein toxin-likeness: does this protein (36-1000 residues) look like a known toxin? Apache-2.0.

A screening signal built on UniProtKB/Swiss-Prot keyword KW-0800 (CC BY 4.0): a homology arm (MMseqs2 best hit to known toxins)
and a learned arm (ESM-2 650M embedding head), evaluated by novelty. It is not proof of toxicity and not proof of safety.
"""
__version__ = "0.1.0"
