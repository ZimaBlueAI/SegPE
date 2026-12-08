#!/usr/bin/env python3
"""Matched gzip-input/native FASTQ-output SegPE competitor benchmark (Linux/WSL)."""
import argparse
from collections import Counter
from contextlib import ExitStack
import gzip
from hashlib import sha256
from itertools import zip_longest
import json
import mmap
import os
from pathlib import Path
import platform
import random
import re
import shutil
from statistics import median
import subprocess
import time

# Adapted from the archived 20261126_acc90/competitors.py (Pheniqs config,
# PAMLD QC flag semantics) and 20261127_cygnus_cetus_opt/trim.py (PE75 setup).
ADAPTER = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"
BASES = "ACGT"
RC = str.maketrans(BASES, "TGCA")
WIDTH = 75
SE_TOOLS = ("segpe", "cutadapt", "pheniqs-mdd", "pheniqs-pamld")
PE_TOOLS = ("segpe", "cutadapt", "fastp")
UNKNOWN = 255
VERSIONS = {"segpe": "0.2.3", "cutadapt": "5.2", "pheniqs": "2.1.0", "fastp": "1.4.0"}
ID = re.compile(rb"@r([0-9]+)(?:/([12]))?$")


def dump(path, value):
    path.write_text(json.dumps(value, indent=2) + "\n", encoding="utf-8")


def digest(path):
    h = sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def sample(i):
    return f"s{i:02d}"


def fixture(root, task, count, seed):
    """Truth row: label/insert length, stratum, then 75 nt + 75 Q per full end."""
    rng = random.Random(seed)

    def dna(n):
        return "".join(rng.choices(BASES, k=n))

    def quals(n):
        return "".join(chr(rng.randrange(63, 74)) for _ in range(n))

    panel = []
    if task == "se":
        while len(panel) < 24:
            code = dna(8)
            if all(sum(a != b for a, b in zip(code, old)) >= 3 for old in panel):
                panel.append(code)
        (root / "refs.fa").write_text("".join(f">{sample(i)}\n{s}\n" for i, s in enumerate(panel)), encoding="ascii")
        (root / "samples.tsv").write_text("".join(f"{sample(i)}\t{s}\t.\t.\t.\t.\t.\n" for i, s in enumerate(panel)), encoding="ascii")
        (root / "inputs.tsv").write_text("R1\tR1.fastq.gz\tIUPAC\n", encoding="ascii")
        strata = ("known_exact", "known_one_substitution_q10", "unknown_one_neighbor_q40", "unknown_one_neighbor_q10")
    else:
        (root / "adapter.fa").write_text(f">adapter\n{ADAPTER}\n", encoding="ascii")
        (root / "empty.fa").touch()
        strata = ("insert55", "insert74", "insert75", "insert90")
    names = ("R1.fastq.gz",) if task == "se" else ("R1.fastq.gz", "R2.fastq.gz")
    totals = Counter()
    with ExitStack() as stack:
        mates = [stack.enter_context(gzip.GzipFile(filename="", fileobj=stack.enter_context((root / name).open("wb")), mode="wb", compresslevel=6, mtime=0)) for name in names]
        truth = stack.enter_context((root / "truth.bin").open("wb"))
        for i in range(count):
            group = i % 10 if task == "se" else i % 4
            if task == "se":
                group = (0, 0, 0, 0, 0, 0, 1, 1, 2, 3)[group]
                label = rng.randrange(len(panel))
                barcode = panel[label]
                q = list("I" * 8)
                if group:
                    pos = rng.randrange(8)
                    barcode = barcode[:pos] + rng.choice(BASES.replace(barcode[pos], "")) + barcode[pos + 1:]
                    if group in (1, 3):
                        q[pos] = "+"
                if group >= 2:
                    label = UNKNOWN
                ends = [(barcode + dna(WIDTH - 8), "".join(q) + quals(WIDTH - 8))]
            else:
                insert_len = (55, 74, 75, 90)[group]
                label = min(insert_len, WIDTH)
                insert = dna(insert_len)
                ends = [((s + ADAPTER)[:WIDTH], quals(WIDTH)) for s in (insert, insert.translate(RC)[::-1])]
            totals[strata[group]] += 1
            truth.write(bytes((label, group)))
            for stream, (s, q) in zip(mates, ends):
                stream.write(f"@r{i}\n{s}\n+\n{q}\n".encode("ascii"))
                truth.write((s + q).encode("ascii"))
    paths = sorted(p for p in root.iterdir() if p.is_file())
    return {"task": task, "records_or_pairs": count, "seed": seed, "strata": strata,
            "counts": totals, "samples": [sample(i) for i in range(len(panel))],
            "truth_row": "uint8 label (SE sample index; 255 unknown) or PE retained length; uint8 stratum index; ASCII sequence and quality (75 bytes each per mate); row index is numeric read ID",
            "inputs": {name: (root / name).stat().st_size for name in names},
            "fixture_sha256": {p.name: digest(p) for p in paths}}, names, panel


def jobs(args, root, data, names, panel, executables):
    r1, *other = [str(data / name) for name in names]
    tools = SE_TOOLS if args.task == "se" else PE_TOOLS
    for rep in range(args.warmups + args.repeats):
        order = tools[rep % len(tools):] + tools[:rep % len(tools)]
        for tool in order:
            d = root / f"{rep:02d}-{tool}"
            d.mkdir()
            base = tool.split("-")[0]
            argv = [executables[base]]
            if base == "cutadapt" and args.cutadapt_python:
                argv += ["-m", "cutadapt"]
            if args.task == "se":
                if tool == "segpe":
                    argv += ["layout", "--inputs", str(data / "inputs.tsv"), "--samples", str(data / "samples.tsv"),
                             "--errors", "0", "--keep-inline-barcodes", "-o", "out"]
                elif tool == "cutadapt":
                    argv += ["--quiet", "-j", "1", "--action=none", "--no-indels", "-e", "0", "-O", "8",
                             "-g", f"^file:{data / 'refs.fa'}", "-o", "{name}.fastq", r1]
                else:
                    alg = tool.split("-")[1]
                    config = {"input": [r1], "threads": 1, "report url": "pheniqs.json",
                              "template": {"transform": {"token": ["0:0:"]}}, "sample": {
                        "algorithm": alg, "transform": {"token": ["0:0:8"]}, "undetermined": {"output": ["unknown.fastq"]},
                        "codec": {"@" + sample(i): {"barcode": [s], "output": [sample(i) + ".fastq"]}
                                  for i, s in enumerate(panel)}}}
                    decoder = config["sample"]
                    if alg == "mdd":
                        decoder["distance tolerance"] = [0]
                    else:
                        decoder.update({"confidence threshold": 0.70, "noise": 0.20})
                    dump(d / "config.json", config)
                    argv += ["mux", "-c", "config.json"]
            else:
                r2 = other[0]
                if tool == "segpe":
                    argv += ["--pe1-fastq", r1, "--pe2-fastq", r2, "--five-art-fa", str(data / "empty.fa"),
                             "--five-idx-fa", str(data / "empty.fa"), "--three-art-fa", str(data / "adapter.fa"),
                             "--length-offset", "0", "--device", "cpu", "-n", "1", "-o", "."]
                elif tool == "cutadapt":
                    argv += ["--quiet", "-j", "1", "-a", ADAPTER, "-A", ADAPTER, "-O", "1",
                             "-e", "0.10", "-o", "R1.fastq", "-p", "R2.fastq", r1, r2]
                else:
                    argv += ["-i", r1, "-I", r2, "-o", "R1.fastq", "-O", "R2.fastq", "-w", "1", "-Q", "-L", "-G",
                             "--dont_eval_duplication", "--adapter_sequence", ADAPTER,
                             "--adapter_sequence_r2", ADAPTER]
            yield {"round": rep, "warmup": rep < args.warmups, "tool": tool, "cwd": str(d), "argv": argv}


def records(path):
    with path.open("rb") as f:
        for h, s, p, q in zip(*[f] * 4, strict=True):
            fields = h.split()
            key = ID.fullmatch(fields[0]) if fields else None
            s, q = s.rstrip(b"\r\n"), q.rstrip(b"\r\n")
            if key is None or not p.startswith(b"+") or len(s) != len(q):
                raise ValueError(f"Malformed FASTQ record in {path}: {h!r}")
            yield int(key[1]), key[2], fields[1:], s, q


def expected(truth, off, mate, length, s, q):
    off += 2 + 2 * WIDTH * mate
    return s == truth[off:off + length] and q == truth[off + WIDTH:off + WIDTH + length]


def score_se(d, tool, fixture_info, truth):
    n = fixture_info["records_or_pairs"]
    seen = bytearray(n)
    groups = [Counter() for _ in fixture_info["strata"]]
    outputs = d / "out" if tool == "segpe" else d
    labels = fixture_info["samples"]
    invalid = {"unclassified", "ambiguous", "conflict"} if tool == "segpe" else {"unknown"}
    outputs_seen = 0
    for path in sorted(outputs.glob("*.fastq")):
        assigned = path.stem.removesuffix("_R1") if tool == "segpe" else path.stem
        if assigned not in labels and assigned not in invalid:
            raise ValueError(f"Unexpected output bin: {path}")
        for idx, mate, fields, s, q in records(path):
            if not 0 <= idx < n or seen[idx] or mate not in (None, b"1"):
                raise ValueError(f"Invalid/duplicate read ID {idx} in {path}")
            seen[idx] = 1
            outputs_seen += 1
            label, group = truth[idx * 152:idx * 152 + 2]
            c = groups[group]
            intact = expected(truth, idx * 152, 0, WIDTH, s, q)
            c["payload_mismatch"] += not intact
            rejected = assigned in invalid
            if tool == "pheniqs-pamld":
                match = re.match(rb"^[0-9]+:([NY]):", fields[0]) if fields else None
                if not match:
                    raise ValueError(f"Missing PAMLD QC flag on read {idx} in {path}")
                c["qc_failed_in_sample_bin"] += not rejected and match[1] == b"Y"
                rejected |= match[1] == b"Y"
            if label == UNKNOWN:
                c["unknown_rejected" if rejected else "unknown_accepted"] += 1
                c["correct_with_payload"] += rejected and intact
            else:
                correct = not rejected and assigned == labels[label]
                c["known_correct" if correct else "known_rejected" if rejected else "known_wrong_sample"] += 1
                c["correct_with_payload"] += correct and intact
    for idx, present in enumerate(seen):
        if not present:
            label, group = truth[idx * 152:idx * 152 + 2]
            groups[group]["unknown_missing" if label == UNKNOWN else "known_missing"] += 1
    totals = sum(groups, Counter())
    known = sum(totals[k] for k in ("known_correct", "known_wrong_sample", "known_rejected", "known_missing"))
    unknown = n - known
    return {"complete": outputs_seen == n, "records_written": outputs_seen, "known": known, "unknown": unknown,
            "totals": totals, "strata": dict(zip(fixture_info["strata"], groups)),
            "recall": totals["known_correct"] / known, "wrong_sample_rate": totals["known_wrong_sample"] / known,
            "far": totals["unknown_accepted"] / unknown,
            "assignment_accuracy": (totals["known_correct"] + totals["unknown_rejected"]) / n,
            "accuracy_with_intact_payload": totals["correct_with_payload"] / n}


def score_pe(d, tool, fixture_info, truth):
    n = fixture_info["records_or_pairs"]
    seen = bytearray(n)
    groups = [Counter() for _ in fixture_info["strata"]]
    names = ("R1.fastq_unclassified.fastq", "R2.fastq_unclassified.fastq") if tool == "segpe" else ("R1.fastq", "R2.fastq")
    paths = sorted(d.glob("*.fastq"))
    if set(p.name for p in paths) != set(names):
        raise ValueError(f"Expected exactly {names}, got {paths}")
    for a, b in zip_longest(*(records(d / name) for name in names)):
        if a is None or b is None or a[0] != b[0] or a[1] not in (None, b"1") or b[1] not in (None, b"2"):
            raise ValueError(f"Unsynchronized paired output in {d}")
        idx = a[0]
        if not 0 <= idx < n or seen[idx]:
            raise ValueError(f"Invalid/duplicate pair ID {idx} in {d}")
        seen[idx] = 1
        off = idx * 302
        length, group = truth[off:off + 2]
        c = groups[group]
        c["pairs_written"] += 1
        ok = [expected(truth, off, m, length, record[3], record[4]) for m, record in enumerate((a, b))]
        c["exact_ends"] += sum(ok)
        c["exact_pairs"] += all(ok)
        c["overtrimmed_ends"] += sum(len(record[3]) < length for record in (a, b))
        c["undertrimmed_ends"] += sum(len(record[3]) > length for record in (a, b))
    for idx, present in enumerate(seen):
        if not present:
            groups[truth[idx * 302 + 1]]["missing_pairs"] += 1
    totals = sum(groups, Counter())
    return {"complete": totals["pairs_written"] == n, "totals": totals,
            "strata": dict(zip(fixture_info["strata"], groups)),
            "exact_end_accuracy": totals["exact_ends"] / (2 * n), "exact_pair_accuracy": totals["exact_pairs"] / n}


def executable(value):
    path = shutil.which(value)
    if path is None:
        raise ValueError(f"Executable not available: {value}")
    # Do not dereference the interpreter symlink: Cutadapt may use a venv.
    return os.path.abspath(path)


def version_rows(executables, args):
    rows = {}
    for name, path in executables.items():
        argv = [path] + (["-m", "cutadapt"] if name == "cutadapt" and args.cutadapt_python else []) + ["--version"]
        checked = subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, check=True)
        version = checked.stdout.strip()
        if not re.search(r"(?<![\w.])" + re.escape(VERSIONS[name]) + r"(?![\w.])", version):
            raise ValueError(f"Expected {name} {VERSIONS[name]} from {path}, got {version!r}")
        rows[name] = {"argv": argv, "version": version, "sha256": digest(Path(path))}
    return rows


def run(job):
    d = Path(job["cwd"])
    env = dict(os.environ, LC_ALL="C")
    with (d / "run.log").open("wb") as log:
        start = time.perf_counter()
        proc = subprocess.run(job["command"], cwd=d, stdout=log, stderr=subprocess.STDOUT, env=env)
        elapsed = time.perf_counter() - start
    rss_path = d / "rss-kib.txt"
    row = dict(job, seconds=elapsed, exit_code=proc.returncode)
    if rss_path.exists() and re.fullmatch(r"\d+\s*", text := rss_path.read_text(encoding="ascii")):
        row["max_rss_kib"] = int(text)
    dump(d / "result.json", row)
    if proc.returncode != 0 or not row.get("max_rss_kib"):
        raise RuntimeError(f"{job['tool']} failed or GNU time returned no valid RSS; see {d / 'run.log'}")
    return row


def spread(values):
    return {"median": median(values), "min": min(values), "max": max(values)}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("task", choices=("se", "pe"))
    p.add_argument("directory", type=Path, help="New output/evidence directory")
    p.add_argument("--records", type=int, default=1_000_000, help="SE reads or PE pairs (default 1000000)")
    p.add_argument("--seed", type=int, default=20261127)
    p.add_argument("--warmups", type=int, default=1)
    p.add_argument("--repeats", type=int, default=5)
    p.add_argument("--cpu", type=int, help="Allowed Linux logical CPU; defaults to first allowed CPU")
    p.add_argument("--revision", required=True, help="SegPE build source identifier; mark dirty builds explicitly")
    p.add_argument("--segpe", default="segpe")
    cutadapt = p.add_mutually_exclusive_group()
    cutadapt.add_argument("--cutadapt", default="cutadapt")
    cutadapt.add_argument("--cutadapt-python", help="Interpreter in the pinned Cutadapt venv (uses python -m cutadapt)")
    p.add_argument("--pheniqs", default="pheniqs")
    p.add_argument("--fastp", default="fastp")
    p.add_argument("--plan-only", action="store_true", help="Generate fixture, configs and commands, but run no timing jobs")
    args = p.parse_args()
    if args.records < 40 or args.warmups < 1 or args.repeats < 2:
        p.error("require at least 40 records/pairs, one warmup and two measured repetitions")
    if platform.system() != "Linux":
        p.error("use Linux/WSL with GNU time and taskset")
    allowed = os.sched_getaffinity(0)
    cpu = min(allowed) if args.cpu is None else args.cpu
    if cpu not in allowed:
        p.error(f"CPU {cpu} is outside allowed affinity: {sorted(allowed)}")
    gnu_time, taskset = executable("/usr/bin/time"), executable("taskset")
    executables = {"segpe": executable(args.segpe), "cutadapt": executable(args.cutadapt_python or args.cutadapt)}
    executables.update({"pheniqs": executable(args.pheniqs)} if args.task == "se" else {"fastp": executable(args.fastp)})
    versions = version_rows(executables, args)
    root = args.directory.resolve()
    root.mkdir(parents=True)
    data = root / "fixture"
    data.mkdir()
    fixture_info, names, panel = fixture(data, args.task, args.records, args.seed)
    schedule = list(jobs(args, root, data, names, panel, executables))
    for job in schedule:
        job["command"] = [taskset, "-c", str(cpu), gnu_time, "-f", "%M", "-o", "rss-kib.txt", "--", *job["argv"]]
    dump(root / "manifest.json", {"harness_sha256": digest(Path(__file__)), "segpe_revision_as_supplied": args.revision,
         "platform": platform.platform(), "python": platform.python_version(), "cpu": cpu, "allowed_cpus": sorted(allowed),
         "tool_versions": versions, "env": {k: os.environ[k] for k in ("LD_LIBRARY_PATH", "PATH") if k in os.environ},
         "output": "native full plain FASTQ; no pre-inflation/post-compression; all reads/pairs required",
         "fixture": fixture_info, "schedule": schedule})
    print(f"Prepared {args.task} benchmark: {root / 'manifest.json'}", flush=True)
    if args.plan_only:
        return
    # Time every run before reading any output for accuracy. No output readback or fsync is timed.
    runs = []
    for job in schedule:
        row = run(job)
        runs.append(row)
        print(f"{job['round']:02d} {job['tool']}: {row['seconds']:.3f} s", flush=True)
    score = score_se if args.task == "se" else score_pe
    with (data / "truth.bin").open("rb") as f, mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ) as truth:
        for row in runs:
            d = Path(row["cwd"])
            row["accuracy"] = score(d, row["tool"], fixture_info, truth)
            outputs = d / "out" if args.task == "se" and row["tool"] == "segpe" else d
            row["fastq_output_bytes"] = sum(p.stat().st_size for p in outputs.glob("*.fastq"))
            dump(d / "result.json", row)
    summary = {}
    for tool in dict.fromkeys(job["tool"] for job in schedule):
        all_rows = [row for row in runs if row["tool"] == tool]
        rows = [row for row in all_rows if not row["warmup"]]
        seconds = [row["seconds"] for row in rows]
        size_mib = sum(fixture_info["inputs"].values()) / 2**20
        equivalent = all(row["accuracy"] == all_rows[0]["accuracy"] for row in all_rows)
        complete = all(row["accuracy"]["complete"] for row in all_rows)
        output_contract = complete and (args.task == "pe" or all(
            not row["accuracy"]["totals"].get("payload_mismatch", 0) for row in all_rows))
        summary[tool] = {"seconds": spread(seconds), "reads_per_s" if args.task == "se" else "pairs_per_s":
                         spread([args.records / s for s in seconds]), "input_mib_per_s": spread([size_mib / s for s in seconds]),
                         "max_rss_kib": spread([row["max_rss_kib"] for row in rows]),
                         "all_runs_complete": complete, "output_contract_met": output_contract, "accuracy_metrics_stable": equivalent,
                         "accuracy": all_rows[0]["accuracy"] if equivalent else None}
    dump(root / "results.json", {"summary": summary, "runs": runs})
    if not all(row["output_contract_met"] and row["accuracy_metrics_stable"] for row in summary.values()):
        raise RuntimeError(f"Output contract violation or unstable runs; see {root / 'results.json'}")
    print(root / "results.json")


if __name__ == "__main__":
    main()
