import argparse
import json
import sys

from .data_dbaasp import (harvest_cytotoxicity, harvest_hemolysis, iter_records, label_rows, reference_sequences,
                          write_training_tsv)
from .model import BioToxModel
from .train import read_reference, read_training, train


def main(argv=None):
    ap = argparse.ArgumentParser(prog="biotox")
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("score", help="score sequences with a trained model directory")
    s.add_argument("--model", required=True)
    s.add_argument("--seq", action="append", default=[])
    s.add_argument("--fasta")
    t = sub.add_parser("train", help="fit a model from your own labelled peptides")
    t.add_argument("--data", required=True, help="TSV: seq, label[, weight]")
    t.add_argument("--reference", required=True, help="unlabelled sequences, none of them in --data")
    t.add_argument("--out", required=True)
    t.add_argument("--flag-rate", type=float, default=0.1963)
    d = sub.add_parser("prepare-dbaasp", help="turn a DBAASP download into a training table and a reference list")
    d.add_argument("--dbaasp", required=True, help="JSON / JSON Lines you downloaded from https://dbaasp.org")
    d.add_argument("--train", required=True, help="output TSV (seq, label, weight)")
    d.add_argument("--reference", required=True, help="output: DBAASP sequences that are not training rows")
    d.add_argument("--cyto-train", help="optional output: the same table for human-cell cytotoxicity (50%% effect rows)")
    a = ap.parse_args(argv)
    if a.cmd == "prepare-dbaasp":
        records = list(iter_records(a.dbaasp))
        rows = label_rows(harvest_hemolysis(records))
        write_training_tsv(rows, a.train)
        ref = reference_sequences(records, [r[0] for r in rows])
        with open(a.reference, "w") as f:
            f.write("\n".join(ref) + "\n")
        print(f"{len(records)} records -> {len(rows)} labelled peptides ({sum(r[1] for r in rows)} hemolytic), "
              f"{len(ref)} reference sequences")
        if a.cyto_train:
            crows = label_rows(harvest_cytotoxicity(records))
            write_training_tsv(crows, a.cyto_train)
            print(f"cytotoxicity: {len(crows)} labelled peptides ({sum(r[1] for r in crows)} cytotoxic)")
        return 0
    if a.cmd == "score":
        seqs = list(a.seq)
        if a.fasta:
            cur = []
            for ln in open(a.fasta):
                ln = ln.strip()
                if ln.startswith(">"):
                    if cur: seqs.append("".join(cur)); cur = []
                elif ln: cur.append(ln.upper())
            if cur: seqs.append("".join(cur))
        print(json.dumps(BioToxModel.load(a.model).score(seqs), indent=1))
    else:
        from .esm import EsmEmbedder
        seqs, y, w = read_training(a.data)
        m = train(seqs, y, w, read_reference(a.reference), EsmEmbedder(), a.out, flag_rate=a.flag_rate)
        print(f"wrote {a.out}: {m.config['n_train']} training rows, {m.config['trees']} trees, threshold {m.config['threshold']:.4f}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
