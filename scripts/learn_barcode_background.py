"""Estimate known barcode and unknown observation frequencies from labelled controls."""
import argparse
from collections import Counter, defaultdict
import hashlib
from pathlib import Path
from learn_panel import rows, BASES


def pool_negatives(known, kinds, counts, negatives, fraction):
    """Shrink counts toward similar barcode neighborhoods at comparable abundance."""
    neighborhoods = defaultdict(list)
    for seq, name in known.items():
        neighborhoods[seq].append((name, kinds[seq], 0, counts[seq] + 1))
        for pos, base in enumerate(seq):
            for other in "ACGT":
                if other != base:
                    observed = seq[:pos] + other + seq[pos+1:]
                    neighborhoods[observed].append((name, kinds[seq], 1, counts[seq] + 1))
    total_negative, total_exposure = Counter(), Counter()
    groups = {}
    for observed, nearby in neighborhoods.items():
        by_sample = defaultdict(list)
        exposure = 0
        for name, kind, distance, abundance in nearby:
            by_sample[name].append((kind, distance))
            exposure += abundance
        signature = tuple(sorted(tuple(sorted(v)) for v in by_sample.values()))
        groups[observed] = signature, exposure
        total_negative[signature] += negatives[observed]
        total_exposure[signature] += exposure
    result = negatives.copy()
    for observed, (signature, exposure) in groups.items():
        expected = total_negative[signature] * exposure / total_exposure[signature]
        result[observed] = (1 - fraction)*negatives[observed] + fraction*expected
    return result


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--barcode-aliases", type=Path, required=True)
    p.add_argument("--controls", nargs="+", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--negative-pooling", type=float, default=0,
                   help="Fraction of the negative count estimated from other barcode neighborhoods of the same type (0 to 1)")
    a = p.parse_args()
    if not 0 <= a.negative_pooling <= 1:
        p.error("negative pooling must be in [0,1]")
    lines = a.barcode_aliases.read_text().splitlines()
    version, cohort = lines[0].split("\t")
    if version != "segpe-barcode-aliases-v1" or not cohort:
        p.error("invalid alias file")
    known = {}
    kinds = {}
    for line in lines[1:]:
        kind, name, seq = line.split("\t")
        if kind not in ("barcode", "alias") or seq in known:
            p.error("duplicate or invalid reference")
        known[seq] = name
        kinds[seq] = kind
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
    if a.negative_pooling:
        negatives = pool_negatives(known, kinds, counts, negatives, a.negative_pooling)
    version = "v2" if a.negative_pooling else "v1"
    with a.out.open("x", encoding="utf8") as f:
        print("segpe-barcode-background-"+version, cohort, sep="\t", file=f)
        for seq, name in sorted(known.items()):
            print("sample", name, seq, counts[seq]+1, sep="\t", file=f)
        for seq,n in sorted(negatives.items()):
            if n <= 0:
                continue
            print("unknown", ".", seq, n, sep="\t", file=f)


if __name__ == "__main__":
    main()
