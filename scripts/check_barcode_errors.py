"""Independent SE regression panel with 6-, 10- and 16-base barcodes."""
import argparse
import random
import subprocess
import tempfile
from collections import Counter
from pathlib import Path

from check_feedback import records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--device", default="cpu")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    rng = random.Random(6186)

    def dna(n):
        return "".join(rng.choices("ACGT", k=n))

    for width, left, right in [(6, "ACTTGG", "CACG"), (10, "GTACTTCGGA", "ACTCAG"), (16, "CCGTAT", "GACTGGA")]:
        root = Path(tempfile.mkdtemp(dir=args.output, prefix=f"barcode-{width}-"))
        codes = []
        while len(codes) < 24:
            new = dna(width)
            if all(sum(x != y for x, y in zip(old, new)) >= 3 for old in codes):
                codes.append(new)
        (root / "index.fa").write_text("".join(f">s{i}\n{s}\n" for i, s in enumerate(codes)))
        (root / "adapter.fa").write_text("".join(f">a{i}\n{left}{s}{right}\n" for i, s in enumerate(codes)))
        (root / "empty.fa").touch()
        truth = {}
        with (root / "x.fq").open("w") as reads:
            for i in range(1200):
                label = i % len(codes)
                code = codes[label]
                pos = rng.randrange(1, width - 1)
                alt = next(c for c in "ACGT" if c != code[pos])
                group = i // 200
                prefix = left
                if group == 1:
                    prefix = left[2:]
                elif group == 2:
                    code = code[:pos] + alt + code[pos + 1:]
                elif group == 3:
                    prefix = left[:2] + "A" + left[2:]
                elif group == 4:
                    code = code[:pos] + code[pos + 1:]
                elif group == 5:
                    code = code[:pos] + alt + code[pos:]
                payload = dna(rng.choice([50, 250, 4000]))
                seq = prefix + code + right + payload
                truth[str(i)] = (f"s{label}", payload, group)
                reads.write(f"@{i}\n{seq}\n+\n{'I' * len(seq)}\n")
        subprocess.run([args.binary.resolve(), "--five-art-fa", root / "adapter.fa", "--five-idx-fa",
                        root / "index.fa", "--three-art-fa", root / "empty.fa", "--pe1-fastq",
                        root / "x.fq", "--error-tolerance", "2", "--ambiguous", "separate",
                        "--device", args.device, "-o", root], check=True)
        counts = Counter()
        for file in root.glob("*.fastq"):
            predicted = file.stem.removeprefix("x_")
            for key, sequence, quality in records(file):
                label, payload, group = truth.pop(key)
                if predicted in {"unknown", "unclassified", "ambiguous"}:
                    counts[group, "rejected"] += 1
                else:
                    assert (predicted, sequence, quality) == (label, payload, "I" * len(payload))
                    counts[group, "correct"] += 1
        assert not truth
        assert sum(counts[g, "correct"] for g in range(6)) >= (1183 if width == 6 else 1200)
        print(width, dict(sorted(counts.items())))


if __name__ == "__main__":
    main()
