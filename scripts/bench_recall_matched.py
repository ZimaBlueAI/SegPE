"""Select SE correction settings on calibration reads, then freeze them for a new panel."""
import argparse
from collections import Counter
import gzip
import json
import os
import platform
import random
import statistics
from pathlib import Path

import bench_matched as bench


def add_indexes(root, info, panel, truth, seed):
    rng = random.Random(seed + 73013)
    codes = []
    while len(codes) < 2 * len(panel):
        code = "".join(rng.choices("ACGT", k=8))
        if all(sum(a != b for a, b in zip(code, old)) >= 3 for old in codes):
            codes.append(code)
    groups = ["known_exact", "known_i1_error", "known_both_errors"]
    for q in ("Q40", "Q10"):
        groups.extend(q+"_"+kind for kind in ("unused", "swapped", "concordant", "both_near"))
    counts = Counter()
    # Absolute row positions in the common benchmark truth format.
    with gzip.open(root/"I1.fq.gz","wt") as first, gzip.open(root/"I2.fq.gz","wt") as second:
        for row in range(info["records_or_pairs"]):
            off = row * 152
            label, original_group = truth[off:off+2]
            barcode = truth[off+2:off+10].decode()
            quality = truth[off+77:off+85].decode()
            if label == bench.UNKNOWN:
                near, = [i for i, ref in enumerate(panel) if sum(a!=b for a,b in zip(ref,barcode)) == 1]
                kind = (row//10) % 4
                index = (len(panel)+near if kind == 0 else
                         (near+rng.randrange(1,len(panel))) % len(panel) if kind == 1 else near)
                group = 3 + (original_group-2)*4 + kind
                mutate = kind == 3
            else:
                index = label
                mutate = original_group == 1 and row//10 % 4 == 3
                group = original_group + int(mutate)
            code, q2 = codes[index], "I"*8
            if mutate:
                pos = rng.randrange(8)
                code = code[:pos]+rng.choice("ACGT".replace(code[pos],""))+code[pos+1:]
                q2 = q2[:pos]+"+"+q2[pos+1:]
            first.write(f"@r{row}\n{barcode}\n+\n{quality}\n")
            second.write(f"@r{row}\n{code}\n+\n{q2}\n")
            truth[off+1] = group
            counts[groups[group]] += 1
    (root/"truth.bin").write_bytes(truth)
    (root/"inputs.tsv").write_text("R1\tR1.fastq.gz\tIUPAC\nI1\tI1.fq.gz\tIUPAC\nI2\tI2.fq.gz\tIUPAC\n")
    (root/"samples.tsv").write_text("".join(f"{name}\t.\t.\t.\t.\t{a}\t{b}\n"
        for name,a,b in zip(info["samples"],panel,codes)))
    info.update(strata=groups,counts=counts,second_indexes=codes[:len(panel)])
    info["fixture_sha256"] = {p.name:bench.digest(p) for p in root.iterdir() if p.is_file()}
    info["inputs"].update({name:(root/name).stat().st_size for name in ("I1.fq.gz","I2.fq.gz")})


def dataset(root, size, seed, dual=False):
    root.mkdir()
    info, _, panel = bench.fixture(root, "se", size, seed)
    truth = bytearray((root / "truth.bin").read_bytes())
    if dual:
        add_indexes(root,info,panel,truth,seed)
    bench.dump(root / "manifest.json", info)
    return root, info, panel, truth


def trial(directory, data, tool, setting, binary, cpu):
    directory.mkdir()
    folder, info, panel, truth = data
    if tool == "segpe":
        args = [binary, "layout", "--inputs", str(folder / "inputs.tsv"), "--samples",
                str(folder / "samples.tsv"), "--keep-inline-barcodes", "-o", "out", *setting]
    else:
        noise, confidence = setting
        config = {"input": [str(folder / "R1.fastq.gz")], "threads": 1, "report url": "pheniqs.json",
                  "template": {"transform": {"token": ["0:0:"]}}, "sample": {
                      "algorithm": "pamld", "transform": {"token": ["0:0:8"]},
                      "undetermined": {"output": ["unknown.fastq"]},
                      "noise": noise, "confidence threshold": confidence,
                      "codec": {"@"+name: {"barcode": [code], "output": [name+".fastq"]}
                                for name, code in zip(info["samples"], panel)}}}
        if "second_indexes" in info:
            config["input"].extend(str(folder/name) for name in ("I1.fq.gz","I2.fq.gz"))
            config["sample"]["transform"]["token"] = ["1:0:8","2:0:8"]
            for codec, second in zip(config["sample"]["codec"].values(),info["second_indexes"]):
                codec["barcode"].append(second)
        bench.dump(directory / "config.json", config)
        args = [binary, "mux", "-c", "config.json"]
    row = bench.run({"cwd": str(directory), "tool": tool,
                     "command": ["taskset", "-c", str(cpu), "/usr/bin/time", "-f", "%M",
                                 "-o", "rss-kib.txt", "--", *args]})
    accuracy = bench.score_se(directory, tool, info, truth)
    if not accuracy["complete"] or accuracy["totals"].get("payload_mismatch"):
        raise ValueError("Incomplete or modified FASTQ output")
    row.update(accuracy=accuracy, setting=setting)
    bench.dump(directory / "result.json", row)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--segpe", type=Path, required=True)
    parser.add_argument("--pheniqs", type=Path, required=True)
    parser.add_argument("--cpu", type=int, required=True)
    parser.add_argument("--dual", action="store_true", help="Use I1 and an independently generated I2 for both tools")
    args = parser.parse_args()
    root = args.directory.resolve()
    root.mkdir()
    binaries = {"segpe": str(args.segpe.resolve()), "pheniqs-pamld": str(args.pheniqs.resolve())}
    grid = {"segpe": [["--errors", "0"], ["--errors", "1"]] +
            [["--errors", "1", "--quality-odds", str(q)] for q in (2, 16, 64, 256, 4096)],
            "pheniqs-pamld": [(n, c) for n in (0.2, 0.05) for c in (0.7, 0.95, 0.9999)]}
    targets = [1.0, 0.75]
    if args.dual:
        grid["segpe"] = [["--errors","0"],["--errors","2"]] + [
            ["--errors",str(e),"--udi-max-mismatch-q",str(q)] for e in (1,2) for q in (9,10,20)]
        grid["pheniqs-pamld"] += [(0.2, 1-10**(-k)) for k in (6,8,10,12)]
    bench.dump(root / "protocol.json", {"targets": targets, "grid": grid, "cpu": args.cpu,
               "system": platform.platform(), "library_path": os.getenv("LD_LIBRARY_PATH"),
               "binary_hashes": {k: bench.digest(Path(p)) for k, p in binaries.items()},
               "seeds": [41701, 91033], "rule": "closest recall, then lowest FAR, then lowest wrong-sample rate, then grid order"})
    cal = dataset(root / "calibration", 10000, 41701, args.dual)
    selected = {}
    for tool, settings in grid.items():
        rows = [trial(root / f"cal-{tool}-{i}", cal, tool, cfg, binaries[tool], args.cpu)
                for i, cfg in enumerate(settings)]
        for target in targets:
            def rank(row):
                a = row["accuracy"]
                return abs(a["recall"]-target), a["far"], a["wrong_sample_rate"]
            selected.setdefault(str(target), {})[tool] = min(rows, key=rank)["setting"]
    bench.dump(root / "frozen.json", selected)
    test = dataset(root / "test", 100000, 91033, args.dual)
    summary = {}
    for target, selection in selected.items():
        rounds = {tool: [] for tool in selection}
        for i in range(6):
            order = list(selection)
            if i % 2:
                order.reverse()
            for tool in order:
                rounds[tool].append(trial(root / f"test-{target}-{i}-{tool}", test, tool,
                                          selection[tool], binaries[tool], args.cpu))
        summary[target] = {}
        for tool, rows in rounds.items():
            accuracy = rows[0]["accuracy"]
            if not all(r["accuracy"] == accuracy for r in rows):
                raise ValueError("Unstable classification")
            times = [r["seconds"] for r in rows[1:]]
            summary[target][tool] = {"setting": selection[tool], "accuracy": accuracy,
                                     "seconds": times, "median_seconds": statistics.median(times)}
    bench.dump(root / "summary.json", summary)


if __name__ == "__main__":
    main()
