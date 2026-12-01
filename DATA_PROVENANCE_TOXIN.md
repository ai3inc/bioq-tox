# Data provenance: protein toxin-likeness model

## Source and terms
UniProtKB/Swiss-Prot (reviewed entries), obtained from https://rest.uniprot.org. **CC BY 4.0** (https://www.uniprot.org/help/license): sequences and annotations may be copied, adapted and redistributed, commercially or not, with attribution. A model trained on CC BY data may be published under another licence provided the attribution is kept; the weights and code of this subpackage are Apache-2.0 and the attribution is in [NOTICE](NOTICE).

Attribution: The UniProt Consortium, *UniProt: the Universal Protein Knowledgebase*, Nucleic Acids Research (UniProt 2025: Nucleic Acids Res. 53, D609-D617).

| | |
|---|---|
| UniProt release | 2026_04 (04-November-2026) |
| Downloaded | 2026-12-01T11:52:54Z |
| Query | `(reviewed:true)`, format TSV, fields: accession, id, reviewed, protein_name, organism_name, organism_id, lineage, lineage_ids, length, sequence, date_created, date_modified, keyword, keywordid, fragment, sequence_version, version |
| File | 576,073 entries, 186,168,682 bytes (gzip), sha256 `b1a9166966e429b25c1249f69b5a7bd6031a24fe20645fbbefbdc099f125b67e` |
| Rebuild | `python -m biotox.toxin.pipeline build-data --raw swissprot_reviewed.tsv.gz --out DATA` (UniProt keeps old releases for a while; a newer release gives a different table) |

## Labels: what they mean
* **Positive** = the entry carries the keyword **KW-0800 "Toxin"**. UniProt applies it to proteins that are poisonous: venom peptides and proteins, bacterial exotoxins and enterotoxins, plant toxins, and also toxin parts of bacterial toxin-antitoxin systems and toxic bacteriocin-like proteins. Its sub-type keywords (neurotoxin, ion channel impairing toxin, hemostasis impairing toxin, cytolysis ...) give the "family" the service reports.
* **Negative** = a reviewed entry without KW-0800. That is *not* "tested and found harmless": it is "not annotated as a toxin in Swiss-Prot".
* Labels are those of release 2026_04 for every entry. An entry created long ago that was given KW-0800 later is a positive in the training data (hindsight on the training side; the time test's own labels are only ever used to test).
* 91% of the toxins are animal proteins (venoms). Bacterial, plant and viral toxins are a small part (283, 123 and 56 of 5,509). Performance on them is reported separately in the model card and is much less certain.

## What was kept
Fragments, sequences with residues outside the 20 standard ones and lengths outside 36-1000 are dropped (24,035 + 9,309 + 1,715 entries); identical sequences are kept once (earliest entry; 86,169 duplicates; 11 non-toxins whose sequence equals a toxin's are dropped). After that: 454,834 entries, of which 5,509 are toxins (5,231 created up to 2022-12-31, 278 from 2023-01-01).

Negatives were sampled to match the toxins' length and taxonomic mix (details in [docs/TOXIN_PREREGISTRATION.md](docs/TOXIN_PREREGISTRATION.md)): 50,381 in the matched sample (9.36 per toxin before 2023, 5.12 after: the pool of newer non-toxins is small), in three tiers (same taxon group and length bin: 7,403; same super-group: 17,210; anywhere: 25,768). Non-toxin proteins of venomous animals and toxin-producing bacteria are therefore present. The sample is still far from natural prevalence (about 1% of Swiss-Prot is KW-0800) and a taxonomy shortcut remains; the model card measures it.

## What is in this repository
* `weights/toxin-0.1-reference_toxins.fasta` - the 5,509 toxin sequences with their UniProt accessions (CC BY 4.0, unchanged sequences).
* `weights/toxin-0.1/ref_all.fasta.gz`, `ref_meta.tsv.gz` - every training sequence (toxins and sampled non-toxins) with accession and label; the homology arm searches it.
* `weights/toxin-0.1/lr_head.npz`, `grids.npz`, `ood.npz` - the trained arrays (plain NumPy, no pickle).
* The data builder and every selection rule: `biotox/toxin/data.py`. The fold assignment and the split files are reproducible from it.

## Not covered
UniProt TrEMBL (unreviewed) entries were not used. Peptides shorter than 36 residues (conotoxins, many venom peptides) are outside this model; see the model card for how it behaves there. A toxin family that UniProt has not annotated, a toxic protein that is not annotated "Toxin", or a designed protein that is toxic by a mechanism unlike any natural toxin is invisible to a model built this way.
