"""Audit SegPE UDI assignment against independent read-name truth, or a built-in fixture."""

import argparse
import csv
import gzip
import json
from collections import Counter
from pathlib import Path
import subprocess


def fixture(root):
    rows = [
        ("exact", "A", "AAAA", "IIII", "CCCC", "IIII"),
        ("at-Q10", "A", "AAAT", "III+", "CCCC", "IIII"),
        ("above-Q10", "A", "AAAT", "III,", "CCCC", "IIII"),
        ("hopped", "UNKNOWN", "AAAA", "IIII", "GGGG", "IIII"),
        ("near-low", "UNKNOWN", "AAAT", "III!", "CCCC", "IIII"),
        ("double-low", "A", "AAAT", "III!", "CCCA", "III!"),
        ("known-B", "B", "TTTT", "IIII", "GGGG", "IIII"),
        ("ambiguous-base", "UNKNOWN", "AAAN", "III!", "CCCC", "IIII"),
    ]
    for filename, columns in [("r1", None), ("i1", (2, 3)), ("i2", (4, 5))]:
        with (root / (filename + ".fq")).open("w") as output:
            for row in rows:
                seq, qual = ("ACTG", "IJKL") if columns is None else (row[columns[0]], row[columns[1]])
                output.write(f"@{row[0]}\n{seq}\n+\n{qual}\n")
    (root / "inputs.tsv").write_text("R1\tr1.fq\tIUPAC\nI1\ti1.fq\tIUPAC\nI2\ti2.fq\tIUPAC\n")
    (root / "samples.tsv").write_text("A\t.\t.\t.\t.\tAAAA\tCCCC\nB\t.\t.\t.\t.\tTTTT\tGGGG\n")
    (root / "truth.tsv").write_text("read_id\tsample\n" + "".join(f"{key}\t{label}\n" for key, label, *_ in rows))
    return tuple(root / f for f in ("inputs.tsv", "samples.tsv", "truth.tsv"))


def audit(directory, samples, truth):
    observed = {}
    for file in sorted(directory.glob("*_R1.fastq*")):
        suffix = "_R1.fastq.gz" if file.name.endswith(".gz") else "_R1.fastq"
        if not file.name.endswith(suffix):
            continue
        label = file.name.removesuffix(suffix)
        if label not in samples and label != "unclassified":
            raise ValueError(f"unexpected output category: {label}")
        with (gzip.open if file.name.endswith(".gz") else open)(file, "rt") as reads:
            for header in reads:
                seq, plus, qual = reads.readline(), reads.readline(), reads.readline()
                if not header.startswith("@") or not plus.startswith("+") or not seq or not qual or len(seq.rstrip()) != len(qual.rstrip()):
                    raise ValueError(f"malformed FASTQ: {file}")
                name = header[1:].split()[0].removesuffix("/1")
                if name in observed:
                    raise ValueError(f"duplicate output read: {name}")
                observed[name] = label
    if observed.keys() != truth.keys():
        raise ValueError(f"truth/output mismatch: missing={len(truth.keys()-observed.keys())}, extra={len(observed.keys()-truth.keys())}")
    stats = Counter({key: 0 for key in ("correct_known", "misassigned_known", "unassigned_known", "false_accept_unknown", "rejected_unknown")})
    for name, intended in truth.items():
        actual = observed[name]
        if intended == "UNKNOWN":
            stats["rejected_unknown" if actual == "unclassified" else "false_accept_unknown"] += 1
        else:
            stats["correct_known" if actual == intended else "unassigned_known" if actual == "unclassified" else "misassigned_known"] += 1
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--inputs", type=Path)
    parser.add_argument("--samples", type=Path)
    parser.add_argument("--truth", type=Path)
    args = parser.parse_args()
    paths = (args.inputs, args.samples, args.truth)
    synthetic = not any(paths)
    if not synthetic and not all(paths):
        parser.error("supply --inputs, --samples and --truth together")
    root = args.output.resolve()
    root.mkdir(parents=True)
    inputs, panel, truth_file = fixture(root) if synthetic else paths
    samples = {line.split("\t", 1)[0] for line in panel.read_text().splitlines() if line and not line.startswith("#")}
    if samples & {"UNKNOWN", "unclassified"}:
        raise ValueError("UNKNOWN and unclassified are reserved by the audit")
    truth = {}
    with truth_file.open(newline="") as source:
        rows = csv.DictReader(source, delimiter="\t")
        if rows.fieldnames != ["read_id", "sample"]:
            raise ValueError("expected read_id and sample TSV columns")
        for row in rows:
            read_id, label = row["read_id"], row["sample"]
            if not read_id or read_id in truth or label not in samples | {"UNKNOWN"}:
                raise ValueError(f"invalid truth row: {row}")
            truth[read_id] = label
    if not truth or len(set(truth.values()) - {"UNKNOWN"}) == 0 or "UNKNOWN" not in truth.values():
        raise ValueError("truth must contain known samples and unknown controls")
    results = {}
    for name, flags in {
        "exact": ["--errors", "0"],
        "rescue_q10_e1": ["--errors", "1", "--udi-max-mismatch-q", "10"],
        "rescue_q10_e2": ["--errors", "2", "--udi-max-mismatch-q", "10"],
    }.items():
        subprocess.run([args.binary.resolve(), "layout", "--inputs", inputs, "--samples", panel,
                        "-o", root / name, *flags], check=True)
        results[name] = audit(root / name, samples, truth)
    if synthetic:
        assert [results[k]["correct_known"] for k in results] == [2, 3, 4], results
        assert [results[k]["false_accept_unknown"] for k in results] == [0, 1, 1], results
        assert all(row["misassigned_known"] == 0 for row in results.values()), results
    (root / "results.json").write_text(json.dumps(results, indent=2) + "\n")
    print(json.dumps(results, indent=2))


if __name__ == "__main__":
    main()
