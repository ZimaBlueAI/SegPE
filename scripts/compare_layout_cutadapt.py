"""Compare complete 5' adapter assignments with independent feedback truth and Cutadapt."""
import argparse
import csv
import gzip
import subprocess
import sys
import tempfile
import time
from collections import Counter
from pathlib import Path

from check_feedback import records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("segpe", type=Path)
    parser.add_argument("feedback", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    truth_path, = args.feedback.rglob("truth.tsv.gz")
    data = truth_path.parent.resolve()
    args.output.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(dir=args.output)).resolve()
    ca = root / "cutadapt"
    ca.mkdir()
    src = data / "reads.fastq"
    fasta = data / "full16.fa"
    lines = fasta.read_text().splitlines()
    assert all(h.startswith(">") for h in lines[::2])
    (root/"samples.tsv").write_text("".join(f"{h[1:]}\t{s}\t.\t.\t.\t.\t.\n"
                                            for h, s in zip(lines[::2], lines[1::2])))
    (root/"inputs.tsv").write_text(f"R1\t{src}\tIUPAC\n", encoding="utf8")
    start=time.perf_counter()
    subprocess.run([args.segpe.resolve(), "layout", "--inputs", root/"inputs.tsv",
                    "--samples", root/"samples.tsv", "-o", root/"segpe"], check=True)
    layout_time=time.perf_counter()-start
    start=time.perf_counter()
    subprocess.run([sys.executable, "-m", "cutadapt", "--quiet", "--cores", "1", "--no-indels", "-e", "0",
                    "-g", "^file:" + str(fasta), "-o", ca/"{name}.fastq", src], check=True)
    print(f"End-to-end seconds: layout={layout_time:.4f}, cutadapt={time.perf_counter()-start:.4f}")
    with gzip.open(truth_path,"rt") as stream:
        truth={r["read_id"]:(r["true_sample"],int(r["true_trim_end"]))
               for r in csv.DictReader(stream,delimiter="\t")}
    original={key:(seq,q) for key,seq,q in records(src)}
    for tool in ["cutadapt","segpe"]:
        unseen=dict(truth)
        stats=Counter()
        for f in (root/tool).glob("*.fastq"):
            sample=f.stem.removesuffix("_R1") if tool=="segpe" else f.stem
            for key, seq, qual in records(f):
                expected, trim = unseen.pop(key)
                rejected = sample in ("unknown","unclassified")
                if expected=="UNKNOWN" and rejected:
                    stats["unknown_rejected"]+=1
                else:
                    assert sample==expected and not rejected, (tool,key,sample,expected)
                    raw,q=original[key]
                    assert (seq,qual)==(raw[trim:],q[trim:]), (tool,key)
                    stats["known_correct"]+=1
        assert not unseen and stats=={"unknown_rejected":5032,"known_correct":94968},stats
        print(tool,dict(stats))


if __name__=="__main__":
    main()
