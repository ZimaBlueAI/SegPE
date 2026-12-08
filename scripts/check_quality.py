"""Compare layout on independent synthetic plates. FASTQ IDs carry no sample labels."""
import argparse
from collections import Counter
from pathlib import Path
import json
import random
import statistics
import subprocess
import tempfile
import time

BASES = "ACGT"
PAYLOAD = "TGCAAGCT"


def distance(a, b):
    return sum(x != y for x, y in zip(a, b))


def plate(seed, size):
    rng = random.Random(seed)
    codes = []
    while len(codes) < 24:
        a = "".join(rng.choices(BASES, k=8))
        b = list(a)
        for j in rng.sample(range(8), 2):
            b[j] = rng.choice(BASES.replace(a[j], ""))
        b = "".join(b)
        if all(min(distance(a, c), distance(b, c)) >= 4 for c in codes):
            codes.extend([a, b])
    records = []
    for _ in range(size):
        label = rng.randrange(len(codes))
        code = codes[label]
        other = codes[label ^ 1]
        differences = [j for j in range(8) if code[j] != other[j]]
        pos = rng.choice(differences)
        obs = list(code)
        q = [rng.randrange(30, 41) for _ in code]
        draw = rng.random()
        if draw < .50:
            kind = "exact"
        elif draw < .72:
            kind = "known_tie"
            obs[pos] = other[pos]
            q[pos] = rng.randrange(5, 14)
        elif draw < .80:
            kind = "known_unique"
            pos = rng.choice([j for j in range(8) if j not in differences])
            obs[pos] = rng.choice(BASES.replace(code[pos], ""))
            q[pos] = rng.randrange(5, 14)
        elif draw < .9485:
            kind = "unknown_near"
            pos = rng.choice([j for j in range(8) if j not in differences])
            obs[pos] = rng.choice(BASES.replace(code[pos], ""))
            label = -1
        elif draw < .95:
            kind = "unknown_overlap"
            obs[pos] = other[pos]
            q[pos] = rng.randrange(5, 14)
            label = -1
        else:
            kind = "unknown_distant"
            while min(distance(obs, c) for c in codes) <= 1:
                obs = rng.choices(BASES, k=8)
            label = -1
        records.append((label, "".join(obs), tuple(q), kind))
    return codes, records


def inputs(root, codes, records):
    (root / "in.tsv").write_text("R1\treads.fq\tIUPAC\n")
    (root / "samples.tsv").write_text("".join(
        f"s{i}\t{c}\t.\t.\t.\t.\t.\n" for i, c in enumerate(codes)))
    with (root / "reads.fq").open("w") as f:
        for i, (_, seq, q, _) in enumerate(records):
            quality = "".join(chr(33 + k) for k in q)
            f.write(f"@r{i}\n{seq}{PAYLOAD}\n+\n{quality}{'I' * len(PAYLOAD)}\n")


def channel_plate(seed, size):
    """All labels share the same Phred error channel, including unknown neighbors."""
    codes, _ = plate(seed, 0)
    rng = random.Random(seed + 1)
    records = []
    for _ in range(size):
        label = rng.randrange(len(codes))
        true = list(codes[label])
        if rng.random() < .2:
            j = rng.randrange(8)
            true[j] = rng.choice(BASES.replace(true[j], ""))
            assert "".join(true) not in codes
            label = -1
        q = tuple(rng.choice((7,10,13)) if rng.random() < .18 else rng.randrange(30,41)
                  for _ in true)
        obs = "".join(rng.choice(BASES.replace(b, "")) if rng.random() < 10**(-v/10) else b
                      for b,v in zip(true,q))
        records.append((label,obs,q,"phred_channel"))
    return codes,records


def metrics(records, predictions):
    c = Counter()
    for (label, _, _, _), predicted in zip(records, predictions, strict=True):
        if label < 0:
            c["unknown"] += 1
            c["false_accept"] += int(predicted >= 0)
        else:
            c["known"] += 1
            c["correct_trimmed"] += int(predicted == label)
            c["wrong_sample"] += int(predicted >= 0 and predicted != label)
    return dict(c)


def run(binary, root, records, tag, flags):
    out = root / tag
    args = [binary, "layout", "--inputs", root/"in.tsv", "--samples", root/"samples.tsv",
            "-o", out, *flags]
    start = time.perf_counter()
    subprocess.run(args, check=True, capture_output=True)
    elapsed = time.perf_counter() - start
    pred = [None] * len(records)
    for path in out.glob("*_R1.fastq"):
        name = path.name.split("_")[0]
        lab = int(name[1:]) if name.startswith("s") else -1
        lines = path.read_text().splitlines()
        for h, seq, sep, qual in zip(*[iter(lines)]*4, strict=True):
            i = int(h[2:])
            assert pred[i] is None and sep == "+"
            _, observed, qualities, _ = records[i]
            assert seq == ("" if lab >= 0 else observed) + PAYLOAD
            assert qual == ("" if lab >= 0 else "".join(chr(q+33) for q in qualities)) + "I"*len(PAYLOAD)
            pred[i] = lab
    assert all(p is not None for p in pred)
    return metrics(records, pred), elapsed


def check_boundaries(binary, root):
    cases = [
        ("indel", "A\t.\t.\t.\t.\tGTGTGG\t.\nB\t.\t.\t.\t.\tGCTGTG\t.\n",
         "GTGTG", "IIIII", ["--indels"], "ambiguous"),
        ("two_indexes", "A\t.\t.\t.\t.\tGTGTGG\tAA\nB\t.\t.\t.\t.\tGCTGTG\tCC\n",
         "GTGTG", "IIIII", ["--indels"], "A"),
    ]
    for tag, rows, seq, qual, extra, expected in cases:
        d = root / tag
        d.mkdir()
        (d/"r.fq").write_text("@r\nAGTC\n+\nIIII\n")
        (d/"i.fq").write_text(f"@r\n{seq}\n+\n{qual}\n")
        (d/"j.fq").write_text("@r\nAA\n+\nII\n")
        (d/"in").write_text("R1\tr.fq\tIUPAC\nI1\ti.fq\tIUPAC\nI2\tj.fq\tIUPAC\n")
        (d/"samples").write_text(rows)
        subprocess.run([binary,"layout","--inputs",d/"in","--samples",d/"samples","-o",d/"out",
                        "--errors","1","--quality-odds","4",*extra],check=True)
        assert (d/"out"/f"{expected}_R1.fastq").read_text().splitlines()[1:] == ["AGTC","+","IIII"]


def check_quality_order(binary, root):
    # Same observations with different qualities. A long common primer contributes
    # no barcode evidence; a duplicate sample row cannot win a second vote.
    d = root / "qualities"
    d.mkdir()
    flanks = "ACGT" * 5
    rows = [f"{name}\t{flanks}{code}\t.\t.\t.\t.\t.\n"
            for name, code in [("A","AAAA"),("A","AAAA"),("B","CCCC"),("C","AACC")]]
    seq = flanks + "AAAC" + PAYLOAD
    qstrings = ("II&I", "III&", "IIII")
    (d/"r.fq").write_text("".join(f"@r{i}\n{seq}\n+\n{'I'*len(flanks)}{q}{'I'*len(PAYLOAD)}\n"
                                  for i,q in enumerate(qstrings)))
    (d/"in").write_text("R1\tr.fq\tIUPAC\n")
    for i, order in enumerate((rows, rows[::-1])):
        (d/"samples").write_text("".join(order))
        out = d/f"out{i}"
        subprocess.run([binary,"layout","--inputs",d/"in","--samples",d/"samples","-o",out,
                        "--errors","1","--quality-odds","2","--online-cache","50"],check=True)
        for n, label in enumerate(("C","A","ambiguous")):
            assert (out/f"{label}_R1.fastq").read_text().splitlines()[0] == f"@r{n}"


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("binary", type=Path)
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    binary = args.binary.resolve()
    args.output.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(dir=args.output)).resolve()
    check_boundaries(binary, root)
    check_quality_order(binary, root)
    methods = {"distance0":["--errors","0"], "distance1":["--errors","1"]}
    for odds in (2, 4, 16, 64, 256, 1024, 4096, 16384):
        methods[f"quality{odds}"] = ["--errors","1","--quality-odds",str(odds)]
    results = {}
    for name, seed in [("validation", 12713), ("holdout", 54037)]:
        d = root / name
        d.mkdir()
        codes, records = plate(seed, 12000)
        inputs(d, codes, records)
        if name == "validation":
            validation = {k:run(binary,d,records,k,flags)[0] for k,flags in methods.items()}
            def select(prefix):
                options = [(m["correct_trimmed"],-m["false_accept"],k) for k,m in validation.items()
                           if k.startswith(prefix) and m["false_accept"] <= .01*m["unknown"]]
                return max(options)[2] if options else "distance0"
            selected = [select("distance"), select("quality")]
            results["validation"] = validation
            results["selected"] = selected
        else:
            # Show the permissive point as well as the settings frozen on validation.
            keys = list(dict.fromkeys(["distance0","distance1","quality16",*selected]))
            timings = {k:[] for k in keys}
            stats = {}
            for rep in range(5):
                for k in (keys if rep % 2 == 0 else keys[::-1]):
                    stats[k], elapsed = run(binary,d,records,f"{k}-{rep}",methods[k])
                    timings[k].append(elapsed)
            # Identical sequences with different quality values must not share a cached decision.
            k = "quality16"
            run(binary,d,records,"cached",methods[k]+["--online-cache","4096"])
            files = lambda p:{f.name:f.read_bytes() for f in p.iterdir() if f.name != "online.tsv"}
            assert files(d/"cached") == files(d/f"{k}-0")
            results["holdout"] = stats
            results["median_seconds"] = {k:statistics.median(v) for k,v in timings.items()}
            # Keep every observed base and truth label while removing informative qualities.
            flat = [(lab, seq, (40,)*len(q), group) for lab,seq,q,group in records]
            flatdir = root/"flat-quality"
            flatdir.mkdir()
            inputs(flatdir,codes,flat)
            results["flat_quality"] = {k:run(binary,flatdir,flat,k,methods[k])[0]
                                       for k in selected}
            codes, challenge = channel_plate(80123,12000)
            channel = root/"phred-channel"
            channel.mkdir()
            inputs(channel,codes,challenge)
            results["phred_channel"] = {k:run(binary,channel,challenge,k,methods[k])[0]
                                        for k in keys}
    (root/"summary.json").write_text(json.dumps(results,indent=2))
    print(root)
    print(json.dumps({k:v for k,v in results.items() if k != "validation"},indent=2))


if __name__ == "__main__":
    main()
