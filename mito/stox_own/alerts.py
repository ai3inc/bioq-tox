"""Structural-alert baselines. Generic: RDKit FilterCatalog (BRENK + NIH + PAINS) match count. Own short lists of textbook alerts for
carcinogenicity (Ashby-Tennant style) and skin sensitisation (Roberts/Enoch mechanistic domains). These are BASELINES, not served rows."""
from __future__ import annotations

from rdkit import Chem
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

_params = FilterCatalogParams()
for c in (FilterCatalogParams.FilterCatalogs.BRENK, FilterCatalogParams.FilterCatalogs.NIH, FilterCatalogParams.FilterCatalogs.PAINS):
    _params.AddCatalog(c)
_cat = FilterCatalog(_params)


def generic_alert_count(mol) -> int:
    return len(_cat.GetMatches(mol))


CARCINOGEN_ALERTS = {                              # textbook genotoxic-carcinogen alerts (Ashby & Tennant 1988; Benigni-Bossa families), written from the literature descriptions
    "aromatic_nitro": "[c][N+](=O)[O-]", "aromatic_nitro2": "[c]N(=O)=O",
    "aromatic_amine": "[c][NX3;H2,H1;!$(NC=O)]", "aromatic_azo": "[c]N=N[c]", "n_nitroso": "N-N=O",
    "alkyl_halide": "[CX4;!$(C(F)(F))][Cl,Br,I]", "epoxide": "C1OC1", "aziridine": "C1NC1", "alkyl_sulfonate_sulfate": "[CX4]OS(=O)(=O)[#6,O]",
    "michael_acceptor": "C=C[CX3]=O", "aldehyde": "[CX3H1](=O)[#6]", "hydrazine": "[NX3][NX3]", "n_mustard": "N(CC[Cl,Br,I])CC[Cl,Br,I]",
    "polycyclic_aromatic": "c1ccc2cc3ccccc3cc2c1", "phenanthrene_like": "c1ccc2c(c1)ccc1ccccc12", "propiolactone": "O=C1CCO1",
    "isocyanate": "N=C=O", "carbamate_N_alkyl": "[NX3]C(=O)O[CX4]", "triazene": "N=NN", "halogenated_aromatic_dioxin_like": "c1cc2Oc3ccccc3Oc2cc1",
    "chloroalkene": "C=C[Cl,Br]", "azide_diazo": "[N-]=[N+]=[C,N]", "vinyl_halide": "[CX3]=[CX3][Cl,Br]",
}
SENSITISER_ALERTS = {                              # Roberts/Enoch domains: SN2, SNAr, Schiff base, Michael acceptor, acyl transfer
    "sn2_alkyl_halide": "[CX4;!$(C(F)(F))][Cl,Br,I]", "sn2_sulfonate": "[CX4]OS(=O)(=O)[#6]", "epoxide": "C1OC1",
    "snar_halo_nitro": "c([F,Cl,Br])c[$(c[N+](=O)[O-]),$(cc[N+](=O)[O-])]", "snar_activated_halide": "[c;$(c1ncccc1),$(c1ccncc1)][F,Cl,Br]",
    "schiff_aldehyde": "[CX3H1](=O)[#6]", "schiff_ketone_1_2_dicarbonyl": "[#6]C(=O)C(=O)[#6]",
    "michael_enone": "[CX3]=[CX3][CX3]=O", "michael_acrylate": "C=CC(=O)[O,N]", "michael_nitroalkene": "C=C[N+](=O)[O-]", "michael_quinone": "O=C1C=CC(=O)C=C1",
    "acyl_halide": "C(=O)[Cl,Br]", "acid_anhydride": "C(=O)OC(=O)", "isocyanate": "N=C=O", "isothiocyanate": "N=C=S", "thiol_reactive_disulfide": "SS",
    "beta_lactone": "O=C1CCO1", "aryl_ester_phenyl": "C(=O)Oc", "aromatic_amine_para": "[NH2]c1ccc([NH2,OH])cc1", "catechol_hydroquinone": "[OH]c1ccc([OH])cc1",
}
_cache: dict = {}


def _compiled(name, table):
    if name not in _cache:
        _cache[name] = [Chem.MolFromSmarts(s) for s in table.values()]
        assert all(p is not None for p in _cache[name]), name
    return _cache[name]


def own_alert_count(mol, kind: str) -> int:
    table = CARCINOGEN_ALERTS if kind == "carcinogenicity" else SENSITISER_ALERTS
    return sum(1 for p in _compiled(kind, table) if mol.HasSubstructMatch(p))
