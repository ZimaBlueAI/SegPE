"""Learn recurrent single-substitution observations from labelled R1-prefix controls."""
import argparse
import hashlib
import math
from collections import Counter, defaultdict
from pathlib import Path

from learn_panel import BASES, rows


def candidates(path, panel, canonical, width, support, precision):
    counts = defaultdict(Counter)
    negatives = positives = 0
    for truth, observed, quality in rows(path):
        if (truth not in panel and truth != "UNKNOWN") or len(observed) != width or (
            set(observed) - set(BASES) or len(quality) != width or
            any(not 33 <= ord(q) <= 126 for q in quality)
        ):
            raise ValueError(f"invalid control record in {path}")
        negatives += truth == "UNKNOWN"
        positives += truth != "UNKNOWN"
        if observed not in canonical:
            counts[observed][truth] += 1
    if not negatives or not positives:
        raise ValueError(f"{path} needs independently labelled sample and UNKNOWN controls")
    result = {}
    for observed, labels in counts.items():
        name, n = labels.most_common(1)[0]
        total = labels.total()
        if name == "UNKNOWN" or n < support or sum(x != y for x, y in zip(observed, panel[name])) != 1:
            continue
        # Lower endpoint of the 95% Wilson interval for the winning fraction,
        # counting both negative controls and other samples against the winner.
        p, z = n / total, 1.96
        lower = (p + z*z/(2*total) - z*math.sqrt((p*(1-p) + z*z/(4*total))/total)) / (1+z*z/total)
        if lower >= precision:
            result[observed] = name
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel", type=Path, required=True)
    parser.add_argument("--controls", type=Path, nargs="+", required=True,
                        help="One truth/observed/quality TSV per independent control batch")
    parser.add_argument("--cohort", required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--min-support", type=int, default=20)
    parser.add_argument("--min-precision", type=float, default=.85,
                        help="Minimum Wilson lower bound per batch")
    args = parser.parse_args()
    if (len(args.controls) < 2 or args.min_support < 1 or not .5 < args.min_precision <= 1 or
            not args.cohort or any(c in args.cohort for c in "\t\r\n")):
        parser.error("require two independent batches, positive support, precision in (0.5,1] and a cohort")
    panel = {}
    for name, seq in rows(args.panel):
        if not name or name == "UNKNOWN" or name in panel or not seq or set(seq) - set(BASES):
            parser.error("invalid barcode panel")
        panel[name] = seq
    canonical = set(panel.values())
    if len(canonical) != len(panel) or len(set(map(len, canonical))) != 1:
        parser.error("barcodes must be unique and of equal length")
    width = len(next(iter(canonical)))
    digests = set()
    agreed = None
    for path in args.controls:
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest in digests:
            parser.error("the same control file appears twice")
        digests.add(digest)
        accepted = candidates(path, panel, canonical, width, args.min_support, args.min_precision)
        agreed = set(accepted.items()) if agreed is None else agreed.intersection(accepted.items())
    with args.out.open("x", encoding="utf8") as out:
        print("segpe-barcode-aliases-v1", args.cohort, sep="\t", file=out)
        for name, seq in sorted(panel.items()):
            print("barcode", name, seq, sep="\t", file=out)
        for observed, name in sorted(agreed):
            print("alias", name, observed, sep="\t", file=out)


if __name__ == "__main__":
    main()
