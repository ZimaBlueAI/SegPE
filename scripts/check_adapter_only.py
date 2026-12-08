"""Check exact 3' adapter-only reads and adjacent boundaries through the SegPE CLI."""
import argparse
import json
from pathlib import Path
import subprocess
import time


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    root = args.output.resolve()
    binary = args.binary.resolve()
    root.mkdir(parents=True, exist_ok=False)
    results = []
    for adapter in ("AGATCG", "AGATCGGAAGAGC", "AGATCGGA" * 16):
        directory = root / str(len(adapter))
        directory.mkdir()
        cases = {
            "adapter-only": (adapter, ""),
            "one-base-insert": ("T" + adapter, "T"),
            "clean": ("C" * 40, "C" * 40),
            "internal": (adapter + "CCCCCC", adapter + "CCCCCC"),
            "short": (adapter[:5], adapter[:5]),
        }
        (directory / "empty.fa").write_bytes(b"")
        (directory / "three.fa").write_text(f">adapter\n{adapter}\n")
        source, expected = [], []
        for name, (read, truth) in cases.items():
            quality = "".join(chr(33 + i % 40) for i in range(len(read)))
            source.extend([f"@{name}", read, "+", quality])
            expected.extend([f"@{name}", truth, "+", quality[:len(truth)]])
        (directory / "reads.fq").write_text("\n".join(source) + "\n")
        (directory / "expected.fq").write_text("\n".join(expected) + "\n")
        command = [str(binary), "--pe1-fastq", "reads.fq", "--three-art-fa", "three.fa",
                   "--five-art-fa", "empty.fa", "--five-idx-fa", "empty.fa",
                   "--seed-len", "6", "--error-tolerance", "0", "--length-offset", "0",
                   "--device", "cpu", "-n", "1", "-o", "out"]
        start = time.perf_counter()
        with (directory / "cli.log").open("wb") as log:
            subprocess.run(command, cwd=directory, stdout=log, stderr=log, check=True)
        elapsed = time.perf_counter() - start
        lines = (directory / "out/reads_unclassified.fastq").read_text().splitlines()
        if len(lines) != len(expected):
            raise ValueError("unexpected number of FASTQ lines")
        failed = [name for i, name in enumerate(cases)
                  if lines[4*i:4*i+4] != expected[4*i:4*i+4]]
        results.append(dict(adapter_length=len(adapter), cases=len(cases), failed=failed,
                            elapsed_seconds=elapsed, command=command))
    summary = json.dumps(results, indent=2)
    (root / "result.json").write_text(summary + "\n")
    print(summary)
    return int(any(row["failed"] for row in results))


if __name__ == "__main__":
    raise SystemExit(main())
