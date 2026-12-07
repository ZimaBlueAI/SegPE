"""Estimate known barcode and unknown observation frequencies from labelled controls."""
import argparse
from collections import Counter
import hashlib
from pathlib import Path
from learn_panel import rows, BASES


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--barcode-aliases", type=Path, required=True)
    p.add_argument("--controls", nargs="+", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    lines = a.barcode_aliases.read_text().splitlines()
    version, cohort = lines[0].split("\t")
    if version != "segpe-barcode-aliases-v1" or not cohort:
        p.error("invalid alias file")
    known = {}
    for line in lines[1:]:
        kind, name, seq = line.split("\t")
        if kind not in ("barcode", "alias") or seq in known:
            p.error("duplicate or invalid reference")
        known[seq] = name
    widths = {len(s) for s in known}
    if len(widths) != 1 or not 2 <= next(iter(widths)) <= 32:
        p.error("expected fixed 2 to 32 nt barcodes")
    counts = Counter()
    negatives = Counter()
    hashes = set()
    labels = set(known.values())
    for path in a.controls:
        with path.open("rb") as f:
            digest = hashlib.file_digest(f, "sha256").digest()
        if digest in hashes:
            p.error("duplicate control file")
        hashes.add(digest)
        pos = neg = 0
        for name, seq, q in rows(path):
            if len(seq) not in widths or set(seq) - set(BASES) or len(q) != len(seq):
                p.error("invalid control observation")
            if name == "UNKNOWN":
                negatives[seq] += 1
                neg += 1
            elif name in labels:
                pos += 1
                if known.get(seq) == name:
                    counts[seq] += 1
            else:
                p.error("control sample absent from barcode table")
        if not pos or not neg:
            p.error("each batch needs positive and negative controls")
    if len(hashes) < 2:
        p.error("supply at least two independent control batches")
    with a.out.open("x", encoding="utf8") as f:
        print("segpe-barcode-background-v1", cohort, sep="\t", file=f)
        for seq, name in sorted(known.items()):
            print("sample", name, seq, counts[seq]+1, sep="\t", file=f)
        for seq,n in sorted(negatives.items()):
            print("unknown", ".", seq, n, sep="\t", file=f)


if __name__ == "__main__":
    main()
