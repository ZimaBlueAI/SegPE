"""Score the November 25 feedback FASTQs by read ID, including trimmed sequence and quality."""
import argparse
import csv
import gzip
import json
import subprocess
import tempfile
import time
from collections import Counter
from pathlib import Path


def records(path):
    with path.open(encoding="ascii") as stream:
        for header in stream:
            seq, plus, qual = (stream.readline().rstrip("\r\n") for _ in range(3))
            assert header.startswith("@") and plus.startswith("+") and len(seq) == len(qual), path
            yield header.split()[0][1:], seq, qual


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("feedback", type=Path)
    parser.add_argument("output", type=Path, help="each run gets a fresh subdirectory")
    parser.add_argument("--device", default="cpu")
    parser.add_argument("--baseline", action="store_true", help="report discrepancies without failing")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    truth_file, = args.feedback.rglob("truth.tsv.gz")
    real_file, = args.feedback.rglob("all_reads.fastq")
    with gzip.open(truth_file, "rt") as stream:
        simulated = {r["read_id"]: (r["true_sample"], int(r["true_trim_end"]))
                     for r in csv.DictReader(stream, delimiter="\t")}
    metadata = json.loads((real_file.parent / "候选标签与原read信息.json").read_text(encoding="utf-8"))
    failed = False
    for name, errors in [("reads", 0), ("reads", 1), ("loss1", 1), ("loss2", 2),
                         ("full_control", 0), ("all_reads", 1), ("all_reads", 2)]:
        root = truth_file.parent if name == "reads" else real_file.parent
        source = root / (name + ".fastq")
        out = Path(tempfile.mkdtemp(prefix=f"{name}-e{errors}-", dir=args.output))
        start = time.perf_counter()
        subprocess.run([args.binary.resolve(), "--five-art-fa", root / "full16.fa", "--five-idx-fa",
                        root / "index6.fa", "--three-art-fa", root / "empty.fa", "--pe1-fastq", source,
                        "--device", args.device, "--ambiguous", "separate", "--error-tolerance",
                        str(errors), "--num-threads", "4", "--length-offset", "0", "-o", out], check=True)
        elapsed = time.perf_counter() - start
        inputs = {key: (seq, qual) for key, seq, qual in records(source)}
        counts = Counter()
        for file in out.glob("*.fastq"):
            label = file.stem.removeprefix(name + "_")
            for key, seq, qual in records(file):
                original, quality = inputs.pop(key)
                if name == "reads":
                    expected, trim = simulated[key]
                else:
                    row = metadata[key]
                    loss = row["prefix_loss_pattern"]
                    expected = row["sequence_supported_label"] if loss <= errors else "UNKNOWN"
                    trim = len(row["reference"]) - loss
                rejected = label in {"unknown", "unclassified", "ambiguous"}
                if expected == "UNKNOWN":
                    counts["rejected" if rejected else "false_accept"] += 1
                elif label != expected:
                    counts["missed" if rejected else "wrong_label"] += 1
                elif (seq, qual) != (original[trim:], quality[trim:]):
                    counts["wrong_trim"] += 1
                else:
                    counts["correct"] += 1
        counts["missing"] = len(inputs)
        failed |= any(n for k, n in counts.items() if k not in {"correct", "rejected"})
        print(name, errors, f"{elapsed:.4f}s", dict(counts), flush=True)
    if failed and not args.baseline:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
