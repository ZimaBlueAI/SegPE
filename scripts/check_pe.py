"""Check paired-end adapter trimming against independently constructed FASTQ truth."""
import argparse
from collections import Counter
from itertools import combinations
from pathlib import Path
import random
import subprocess
import tempfile


ADAPTER = "AGATCGGAAGAGCTAGGCTA"
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def rc(seq):
    return seq.translate(COMPLEMENT)[::-1]


def cases():
    rng = random.Random(23027)

    def dna(alphabet, size):
        return "".join(rng.choices(alphabet, k=size))

    for tail in range(1, 8):
        insert = dna("ACGT", 64 - tail)
        yield f"short-tail-{tail}", (insert, rc(insert)), (tail, tail)
    insert = dna("ACGT", 59)
    yield "asymmetric-tail", (insert, rc(insert)), (1, 5)
    insert = dna("ACGT", 58)
    yield "one-visible-tail", (insert, rc(insert)), (0, 6)

    fragment = dna("ACGT", 84)
    yield "no-trim-overlap", (fragment[:64], rc(fragment[-64:])), (0, 0)
    fragment = dna("ACGT", 160)
    yield "no-trim-disjoint", (fragment[:64], rc(fragment[-64:])), (0, 0)
    insert = dna("ACGT", 62)
    yield "no-trim-flush", (insert, rc(insert)), (0, 0)
    # Both reads overlap by 52 bases, but R1 ends in a long adapter-like motif
    # that is internal to the original fragment, not a sequenced adapter.
    fragment = "AGCACGCCGTACGTCCAGTCCGGCATGGCTTTACGAGTTCTGCTATGAGATCGGAAGAGCTAGGCTAATACGCTGT"
    yield "no-trim-internal-adapter", (fragment[:64], rc(fragment[-64:])), (0, 0)

    # Two-base ALPHABETS, not two-nucleotide inserts: exact, varied read pairs
    # on every two-base alphabet, with different lengths and short tails.
    for pair in combinations("ACGT", 2):
        alphabet = "".join(pair)
        for tail in range(1, 5):
            insert = dna(alphabet, 62 - tail)
            assert len({insert[i:i + 5] for i in range(len(insert) - 4)}) >= 8
            yield f"two-base-{alphabet}-{tail}", (insert, rc(insert)), (tail, tail)
    repeat = "AC" * 30
    yield "no-trim-two-base-repeat", (repeat, rc(repeat)), (0, 0)


def fastq(header, seq, qual):
    return f"{header}\n{seq}\n+\n{qual}\n"


def read_output(path):
    observed = {}
    with path.open(encoding="ascii") as f:
        for header, seq, plus, qual in zip(f, f, f, f, strict=True):
            header, seq, plus, qual = (line.rstrip("\n") for line in (header, seq, plus, qual))
            assert header.startswith("@") and plus == "+" and len(seq) == len(qual), (path, header)
            key = header.split()[0]
            assert key not in observed, (path, key, "duplicate")
            observed[key] = (header, seq, qual)
    return observed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(prefix="pe-check-", dir=args.output)).resolve()
    print("PE oracle artifacts:", root, flush=True)
    expected = [{}, {}]
    categories = Counter()
    fixture = list(cases())
    for end in range(2):
        with (root / f"R{end + 1}.fq").open("w", encoding="ascii", newline="\n") as f, (
            root / f"expected-R{end + 1}.fastq"
        ).open("w", encoding="ascii", newline="\n") as truth:
            for ordinal, (read_id, inserts, tails) in enumerate(fixture):
                seq = inserts[end]
                raw = seq + ADAPTER[:tails[end]]
                q = "".join(chr(33 + (ordinal + 11 * end + 7 * i) % 41) for i in range(len(raw)))
                key = f"@{read_id}/{end + 1}"
                header = f"{key} lane:oracle"
                f.write(fastq(header, raw, q))
                expected[end][key] = (header, seq, q[:len(seq)])
                truth.write(fastq(*expected[end][key]))
                if end == 0:
                    categories["two-base" if read_id.startswith("two-base") else
                               "no-trim" if read_id.startswith("no-trim") else "short-tail"] += 1

    (root / "empty.fa").touch()
    (root / "adapter.fa").write_text(f">adapter\n{ADAPTER}\n", encoding="ascii", newline="\n")
    output = root / "out"
    output.mkdir()
    command = [args.binary.resolve(), "--pe1-fastq", "R1.fq", "--pe2-fastq", "R2.fq",
               "--five-art-fa", "empty.fa", "--five-idx-fa", "empty.fa",
               "--three-art-fa", "adapter.fa", "--length-offset", "0", "--device", "cpu",
               "-n", "1", "-o", "out"]
    with (root / "segpe.log").open("wb") as log:
        subprocess.run(command, cwd=root, stdout=log, stderr=subprocess.STDOUT, check=True)
    names = {f"R{end}_unclassified.fastq" for end in (1, 2)}
    files = {p.name for p in output.glob("*.fastq")}
    assert files == names, (files, names)
    for end in (1, 2):
        observed = read_output(output / f"R{end}_unclassified.fastq")
        truth = expected[end - 1]
        assert observed.keys() == truth.keys(), (end, observed.keys() ^ truth.keys())
        for key in truth:
            assert observed[key] == truth[key], (key, observed[key], truth[key])
    print(f"All PE checks passed: {len(fixture)} pairs, {dict(categories)}")


if __name__ == "__main__":
    main()
