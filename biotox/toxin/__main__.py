"""python -m biotox.toxin score --model weights/toxin-0.1 --seq SEQUENCE [--seq SEQUENCE ...]   (needs MMseqs2 on PATH and `pip install biotox[esm]`)"""
import argparse
import json

from .score import ToxinModel


def main():
    ap = argparse.ArgumentParser(prog="biotox.toxin")
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("score"); p.add_argument("--model", required=True); p.add_argument("--seq", action="append", required=True)
    p.add_argument("--esm-dir", default=None, help="a local copy of the pinned ESM-2 files; default: download the pinned revision from Hugging Face")
    p.add_argument("--mmseqs", default=None); p.add_argument("--threads", type=int, default=2)
    a = ap.parse_args()
    m = ToxinModel(a.model, mmseqs=a.mmseqs, threads=a.threads)
    if a.esm_dir:
        m.cfg["esm"]["local_dir"] = a.esm_dir
    print(json.dumps(m.score([s.strip().upper() for s in a.seq]), indent=1))


if __name__ == "__main__":
    main()
