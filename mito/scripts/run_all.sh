#!/bin/bash
# Full evaluation of every endpoint table (protocol docs/g2_protocol.md). Run in a pod: bash scripts/run_all.sh TABLES RESULTS WEIGHTS
T=${1:-/root/tables}; R=${2:-/root/results}; W=${3:-/root/weights}
mkdir -p "$R" "$W"
cd "$(dirname "$0")/.."
run() { python -W ignore scripts/run_endpoint.py --table "$T/$1.tsv" --endpoint "$1" --out "$R" --weights "$W" --repeats 3 --jobs 8 --boot 1000 "${@:2}" > "$R/$1.log" 2>&1; echo "done $1 $(date +%T)"; }
run dev_fetal
run repro_performance
run kidney
run nervous_system
run haematology
run thyroid_in_vivo
run carcinogenicity_cpdb --alerts carcinogenicity --external "$T/neoplastic_toxref.tsv"
run dna_damage_cell
run thyroid_axis_in_vitro
run mito_membrane_potential
run cytotox_hek293
run cytotox_hepg2
for e in casp3_hepg2 hdac_inhibition er_stress_response hif1_hypoxia ap1_signalling nfkb_signalling shh_pathway; do run $e; done
echo ALL_DONE
