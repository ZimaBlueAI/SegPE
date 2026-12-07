#!/usr/bin/env python3
"""Pool substitutions by Phred in independent, known eight-base R1 control reads."""
import argparse
import csv
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--controls", required=True, type=Path,
                        help="TSV header: expected, observed, quality (Phred+33)")
    parser.add_argument("--cohort", required=True, help="Library/sequencer control cohort")
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    if not args.cohort.strip() or any(c in args.cohort for c in "\t\r\n"):
        parser.error("cohort must be a nonempty single TSV field")
    counts = [[0, 0] for _ in range(94)]
    with args.controls.open(encoding="ascii", newline="") as handle:
        rows = csv.reader(handle, delimiter="\t")
        if next(rows, None) != ["expected", "observed", "quality"]:
            parser.error("controls must have columns expected, observed, quality")
        for i, row in enumerate(rows, 2):
            if (len(row) != 3 or any(len(s) != 8 for s in row)
                    or any(c not in "ACGT" for c in row[0] + row[1])
                    or any(not 33 <= ord(c) <= 126 for c in row[2])):
                parser.error(f"invalid eight-base control at line {i}")
            for expected, observed, quality in zip(*row):
                count = counts[ord(quality) - 33]
                count[0] += expected != observed
                count[1] += 1
    if not any(n for _, n in counts) or any(n > 2**32 - 1 for _, n in counts):
        parser.error("need 1 to 4294967295 control observations for each reported Phred")
    with args.out.open("x", encoding="utf8", newline="") as out:
        print("segpe-r1-error-profile-v1", args.cohort, sep="\t", file=out)
        for q, (errors, trials) in enumerate(counts):
            if trials:
                print(q, errors, trials, sep="\t", file=out)


if __name__ == "__main__":
    main()
