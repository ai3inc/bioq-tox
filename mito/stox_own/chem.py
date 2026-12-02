"""Structure standardisation, fingerprints, descriptors. RDKit only (version is pinned by the service image and recorded in every weights file)."""
from __future__ import annotations

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, rdFingerprintGenerator
from rdkit.Chem.MolStandardize import rdMolStandardize

RDLogger.DisableLog("rdApp.*")

ALLOWED = {1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53}      # H B C N O F Si P S Cl Se Br I
MIN_HEAVY, MAX_HEAVY = 3, 100
FP_BITS = 2048
_gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=FP_BITS)
_uncharger = rdMolStandardize.Uncharger()
_chooser = rdMolStandardize.LargestFragmentChooser(preferOrganic=True)
_DESC_ALL = dict(Descriptors.descList)
# Ipc is astronomically large for big molecules; the rest are the stock 2D descriptors.
DESCRIPTOR_NAMES = [n for n, _ in Descriptors.descList if n != "Ipc"]


def standardise(smiles: str):
    """-> (mol, canonical_smiles_no_stereo, inchikey14) or (None, reason, None). Never raises."""
    try:
        if not isinstance(smiles, str) or not smiles.strip() or len(smiles) > 2000:
            return None, "empty_or_too_long", None
        m = Chem.MolFromSmiles(smiles.strip())
        if m is None:
            return None, "unparsable", None
        m = _chooser.choose(m)
        m = _uncharger.uncharge(m)
        Chem.RemoveStereochemistry(m)
        Chem.SanitizeMol(m)
        if not any(a.GetAtomicNum() == 6 for a in m.GetAtoms()):
            return None, "no_carbon", None
        if any(a.GetAtomicNum() not in ALLOWED for a in m.GetAtoms()):
            return None, "element_not_covered", None
        n = m.GetNumHeavyAtoms()
        if n < MIN_HEAVY:
            return None, "too_small", None
        if n > MAX_HEAVY:
            return None, "too_large", None
        smi = Chem.MolToSmiles(m)
        m = Chem.MolFromSmiles(smi)
        ik = Chem.MolToInchiKey(m)
        return m, smi, ik[:14] if ik else None
    except Exception:
        return None, "standardisation_failed", None


def count_fp(mol) -> np.ndarray:
    return _gen.GetCountFingerprintAsNumPy(mol).astype(np.float32)


def bit_fp(mol) -> np.ndarray:
    """2048 bits as uint8 0/1 (same generator as the count vector)."""
    return np.asarray(_gen.GetFingerprintAsNumPy(mol), dtype=np.uint8)


def descriptors(mol, names=None) -> np.ndarray:
    out = []
    for n in names or DESCRIPTOR_NAMES:
        try:
            v = float(_DESC_ALL[n](mol))
        except Exception:
            v = np.nan
        out.append(v if np.isfinite(v) else np.nan)
    a = np.asarray(out, dtype=np.float64)
    return np.clip(a, -1e6, 1e6)


def featurise(mols, names=None):
    """-> (counts [n, 2048] float32, bits [n, 2048] uint8, desc [n, d] float64)"""
    C = np.stack([count_fp(m) for m in mols])
    B = np.stack([bit_fp(m) for m in mols])
    D = np.stack([descriptors(m, names) for m in mols])
    return C, B, D


# ---- Tanimoto on bit matrices -------------------------------------------------------------------------------------
_POP = np.array([bin(i).count("1") for i in range(256)], dtype=np.uint16)


def pack(B: np.ndarray) -> np.ndarray:
    return np.packbits(B, axis=1)


def tanimoto_to(qpacked: np.ndarray, Tpacked: np.ndarray) -> np.ndarray:
    """Tanimoto of ONE packed query [256] against a packed matrix [n, 256]."""
    inter = _POP[np.bitwise_and(Tpacked, qpacked)].sum(axis=1).astype(np.float64)
    a = float(_POP[qpacked].sum())
    b = _POP[Tpacked].sum(axis=1).astype(np.float64)
    den = a + b - inter
    return np.where(den > 0, inter / den, 0.0)


def tanimoto_matrix(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """All-pairs Tanimoto [nA, nB] on UNPACKED 0/1 bit matrices (BLAS matrix product; chunked to bound memory)."""
    Af, Bf = A.astype(np.float32), B.astype(np.float32)
    pa, pb = Af.sum(axis=1), Bf.sum(axis=1)
    out = np.empty((len(Af), len(Bf)), dtype=np.float32)
    for i in range(0, len(Af), 1024):
        inter = Af[i:i + 1024] @ Bf.T
        den = pa[i:i + 1024, None] + pb[None, :] - inter
        out[i:i + 1024] = np.where(den > 0, inter / np.maximum(den, 1e-9), 0.0)
    return out
