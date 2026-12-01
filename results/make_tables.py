"""Markdown tables of the model card, generated from results/final_results.json (no number in the card is typed by hand)."""
import json, sys
r = json.load(open(sys.argv[1] if len(sys.argv) > 1 else "results/final_results.json"))
ARMS = [("H", "homology: best MMseqs2 hit to a training toxin"), ("NN", "1-NN over toxins and non-toxins"), ("LR", "**ESM-2 + logistic regression (selected)**"),
        ("RF", "ESM-2 + random forest (not selected)"), ("B_H_LR", "blend homology + LR"), ("B_H_RF", "blend homology + forest"), ("length", "length only"),
        ("composition", "composition + length (logistic)"), ("composition_forest", "composition forest (residues + dipeptides)"), ("taxonomy", "taxonomy only (lineage names)"),
        ("taxonomy_length", "taxonomy + length"), ("LR_group_balanced_posthoc", "LR, taxon-group-balanced weights (post hoc)"), ("random", "random scores")]
BANDS = ["<0.30", "0.30-0.60", "0.60-0.90", ">=0.90", "all"]


def f3(x): return "-" if x is None or x != x else f"{x:.3f}"


def cell(x, key):
    if key + "_ci" in x:
        lo, hi = x[key + "_ci"]
        return f"{x[key]:.3f} [{lo:.3f}, {hi:.3f}]"
    return f"{x[key]:.3f}"


def table(t, key, arms=ARMS, title=""):
    hdr = "| arm | " + " | ".join(f"{b} (n={t[b]['n']}, tox {t[b]['positives']})" + ("" if t[b]["interval_claim"] else " *no interval*") for b in BANDS) + " |"
    out = [hdr, "|---|" + "---|" * len(BANDS)]
    for a, name in arms:
        out.append(f"| {name} | " + " | ".join(cell(t[b][a], key) for b in BANDS) + " |")
    out.append("| prevalence (AUPRC of a random score) | " + " | ".join(f3(t[b]["prevalence"]) for b in BANDS) + " |" if key == "auprc" else "")
    return "\n".join(x for x in out if x)


def recall_table(t, arms):
    hdr = "| arm (threshold at 1% / 5% of validation non-toxins) | " + " | ".join(BANDS) + " |"
    out = [hdr, "|---|" + "---|" * len(BANDS)]
    for a, name in arms:
        cells = []
        for b in BANDS:
            x = t[b][a]
            cells.append(f"{f3(x.get('recall_fpr1'))} ({f3(x.get('fpr_fpr1'))}) / {f3(x.get('recall_fpr5'))} ({f3(x.get('fpr_fpr5'))})")
        out.append(f"| {name} | " + " | ".join(cells) + " |")
    return "\n".join(out)


MAIN = [a for a in ARMS if a[0] in ("H", "NN", "LR", "RF", "taxonomy", "composition_forest")]
for name, title in (("test_time", "TIME TEST (entries created from 2023-01-01; natural prevalence)"), ("test_cluster", "CLUSTER TEST (held-out 30% clusters of the matched sample)")):
    t = r[name]["all_rows"]
    print(f"### {title}\n\nAUROC (95% cluster-bootstrap interval)\n\n{table(t, 'auroc')}\n\nAUPRC\n\n{table(t, 'auprc')}\n\nRecall (realised false-positive rate) at the arm's own 1% / 5% threshold\n\n{recall_table(t, MAIN)}\n")
