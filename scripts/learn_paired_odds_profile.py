#!/usr/bin/env python3
"""Fit a SegPE paired-odds profile from independently labelled barcode controls."""
import argparse
import csv
import gzip
import math
import struct
from pathlib import Path

BASE = {base: i for i, base in enumerate("ACGT")}
HEADER = ["end", "role", "reference", "observed", "quality"]


def fit(source):
    counts = [[[[0] * 4 for _ in range(4)] for _ in range(94)] for _ in range(2)]
    foreign = [[0] * 4 for _ in range(2)]
    widths = [None, None]
    opener = gzip.open if source.suffix == ".gz" else open
    with opener(source, "rt", encoding="ascii", newline="") as stream:
        rows = csv.DictReader(stream, delimiter="\t")
        if rows.fieldnames != HEADER:
            raise ValueError("expected tab-separated columns: " + ", ".join(HEADER))
        for row in rows:
            end, role, ref, obs, qual = (row[k] for k in HEADER)
            if (None in row or end not in ("R1", "R2") or role not in ("known", "foreign")
                    or not ref or not obs or not qual or len(ref) > 32
                    or len(ref) != len(obs) or len(ref) != len(qual)
                    or any(b not in BASE for b in ref + obs)
                    or any(not 33 <= ord(q) <= 126 for q in qual)):
                raise ValueError(f"invalid control at line {rows.line_num}")
            e = int(end[1]) - 1
            if widths[e] not in (None, len(ref)):
                raise ValueError(f"inconsistent {end} barcode width at line {rows.line_num}")
            widths[e] = len(ref)
            for a, b, q in zip(ref, obs, qual):
                if role == "foreign":
                    foreign[e][BASE[a]] += 1
                else:
                    counts[e][ord(q)-33][BASE[a]][BASE[b]] += 1

    frequencies, factors = [], []
    for e in range(2):
        total = sum(foreign[e])
        if not total or not any(sum(row) for group in counts[e] for row in group):
            raise ValueError(f"both known and foreign controls required for R{e+1}")
        freq = [(n+1)/(total+4) for n in foreign[e]]
        if 2 * sum(n * math.log(4*f) for n, f in zip(foreign[e], freq)) <= 3 * math.log(max(2,total)):
            freq = [0.25] * 4
        frequencies.extend(freq)
        for q, group in enumerate(counts[e]):
            error = min(0.75, 10**(-q/10))
            prior = [[1-error if a==b else error/3 for b in range(4)] for a in range(4)]
            fitted = [[(n+32*p)/(sum(row)+32) for n,p in zip(row,pr)]
                      for row,pr in zip(group,prior)]
            gain = sum(group[a][b] * math.log(fitted[a][b]/prior[a][b])
                       for a in range(4) for b in range(4))
            channel = fitted if 2*gain > 12*math.log(max(2,sum(map(sum,group)))) else prior
            for b in range(4):
                marginal = sum(freq[a]*channel[a][b] for a in range(4))
                factors.extend(channel[a][b]/marginal for a in range(4))
    values = frequencies + factors
    return b"SegPE-Paired-Odds-v1\n" + struct.pack(f"<{len(values)}d", *values)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("controls", type=Path)
    parser.add_argument("profile", type=Path)
    args = parser.parse_args()
    try:
        profile = fit(args.controls)
        with args.profile.open("xb") as output:
            output.write(profile)
    except (ValueError, OSError) as error:
        parser.exit(1, f"{error}\n")


if __name__ == "__main__":
    main()
