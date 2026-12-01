import argparse
import json
import sys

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
    a = ap.parse_args(argv)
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
