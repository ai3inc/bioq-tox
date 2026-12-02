#!/usr/bin/env python3
"""Turn results/*.json into the markdown tables of the model card (every number in the cards comes from here, not from typing).
   python scripts/make_results_md.py results > RESULTS.md"""
import glob, json, os, sys

d = sys.argv[1]
R = {os.path.basename(f)[:-5]: json.load(open(f)) for f in sorted(glob.glob(os.path.join(d, "*.json")))}
BANDS = ["<0.4", "0.4-0.6", "0.6-0.8", ">=0.8"]
f3 = lambda x: "-" if x is None else f"{x:.3f}"
ci = lambda c: "-" if not c else f"{c[0]:.3f} to {c[1]:.3f}"


def overview():
    print("| endpoint | compounds | positives | model chosen (folds) | held-out AUROC [95% CI] | strongest trivial baseline (AUROC) | difference [95% CI] | R1 | AUROC band < 0.4 | decision |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for k, r in R.items():
        dd = r["data"]
        if "scores" not in r:
            print(f"| {k} | {dd['n']} | {dd['positives']} ({dd['minority_fraction']:.1%} minority) | - | - | - | - | - | - | **not built** (needs >= 300 compounds and >= 10% minority) |")
            continue
        s, dec, b = r["scores"], r["decision"], r["bootstrap"]
        fam = ", ".join(f"{a} {n}" for a, n in sorted(r["families_chosen"].items(), key=lambda x: -x[1]))
        print(f"| {k} | {dd['n']} | {dd['positives']} ({dd['positives'] / dd['n']:.0%}) | {fam} | {f3(s['model']['all']['auroc'])} [{ci(b['auroc_ci']['model'])}] | {dec['best_baseline']} ({f3(s[dec['best_baseline']]['all']['auroc'])}) | "
              f"{dec['R1_difference']:+.3f} [{ci(dec['R1_ci'])}] | {'yes' if dec['R1_beats_best_baseline_by_0.05_ci_excludes_0'] else 'no'} | {f3(dec['R2_band_lt_0.4_auroc'])} | **{dec['status'].replace('_', ' ')}** |")


def bands(k):
    r = R[k]
    s = r["scores"]
    names = [n for n in s if n not in ("majority",)]
    print(f"\n#### {k}: held-out AUROC by novelty band (max Tanimoto of the compound to its training part), mean of 3 repeats\n")
    print("| band | compounds (positives) | " + " | ".join(names) + " |")
    print("|---|---|" + "---|" * len(names))
    for sc in ["all"] + BANDS:
        n = s["model"][sc]["n_mean"]; p = s["model"][sc]["pos_mean"]
        cell = "-" if n is None else f"{n:.0f} ({p:.0f})"
        print(f"| {sc} | {cell} | " + " | ".join(f3(s[x][sc]["auroc"]) for x in names) + " |")
    print("\nModel in detail (prevalence-matched threshold for MCC / balanced accuracy):\n")
    print("| band | AUROC | 95% CI | AUPRC | MCC | balanced accuracy |")
    print("|---|---|---|---|---|---|")
    for sc in ["all"] + BANDS:
        m = s["model"][sc]
        c = r["bootstrap"]["auroc_ci"]["model"] if sc == "all" else r["bootstrap"]["band_auroc_ci"].get(sc)
        print(f"| {sc} | {f3(m['auroc'])} | {ci(c)} | {f3(m['auprc'])} | {f3(m['mcc'])} | {f3(m['bacc'])} |")
    cal = r["calibration"]; cl = r["calls"]
    print(f"\nCalibration (cross-fitted Platt): Brier {f3(cal['brier_model'])} against {f3(cal['brier_prevalence'])} for the base rate alone. Random-split reference AUROC (same family): {f3(r['random_split_reference']['auroc'])}.")
    print(f"Calls: flag at p >= {f3(cl['t_flag'])} (share of compounds {f3(cl['share_flag'])}, precision {f3(cl['flag_precision'])} against a base rate of {f3(cl['base_rate'])}); clear at p <= {f3(cl['t_clear'])} (share {f3(cl['share_clear'])}, negative predictive value {f3(cl['clear_npv'])}).")
    if "source_split" in r:
        x = r["source_split"]
        print(f"\nSource split: trained on this table, tested on {x['external_table']} ({x['n_after_removing_training_compounds']} compounds not in the training set, {x['pos']} positive): AUROC {f3(x['auroc'])} (nearest-neighbour baseline {f3(x['auroc_nn_baseline'])}); by band: " + "; ".join(f"{b} n={v['n']} AUROC {f3(v['auroc'])}" for b, v in x["bands"].items()))


def sensitivity():
    print("| endpoint | protocol decision (strongest baseline incl. physchem-12) | difference vs the baselines named in the brief only | brief-literal R1 | status if only the brief's baselines counted |")
    print("|---|---|---|---|---|")
    for k, r in R.items():
        if "sensitivity_brief_literal_baselines" not in r:
            continue
        x = r["sensitivity_brief_literal_baselines"]
        print(f"| {k} | {r['decision']['status'].replace('_', ' ')} | {x['diff']:+.3f} [{ci(x['ci'])}] vs {x['best_baseline']} | {'yes' if x['R1'] else 'no'} | {x['would_be_status'].replace('_', ' ')} |")


if __name__ == "__main__":
    print("## Overview\n"); overview()
    print("\n## Sensitivity: the brief's own baseline list\n"); sensitivity()
    print("\n## By novelty band")
    for k, r in R.items():
        if "scores" in r:
            bands(k)
