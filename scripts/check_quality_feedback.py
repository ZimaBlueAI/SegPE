"""Audit an existing 1125 truth file or the six-base barcode deletion fixture with layout."""
import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path
import subprocess
import tempfile
from check_feedback import records


def run(binary, root, tag, source, refs, flags):
    work = root/tag
    work.mkdir()
    lines = refs.read_text().splitlines()
    (work/"samples").write_text("".join(f"{h[1:]}\t{seq}\t.\t.\t.\t.\t.\n"
                                        for h,seq in zip(lines[::2],lines[1::2],strict=True)))
    (work/"in").write_text(f"R1\t{source.resolve()}\tIUPAC\n",encoding="utf8")
    out = work/"out"
    subprocess.run([binary,"layout","--inputs",work/"in","--samples",work/"samples","-o",out,*flags],
                   check=True)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("binary",type=Path)
    ap.add_argument("output",type=Path)
    ap.add_argument("--feedback",type=Path,required=True)
    ap.add_argument("--barcode-six",type=Path,required=True)
    a = ap.parse_args()
    binary = a.binary.resolve()
    a.output.mkdir(parents=True,exist_ok=True)
    root = Path(tempfile.mkdtemp(dir=a.output)).resolve()
    truthfile, = a.feedback.rglob("truth.tsv.gz")
    data = truthfile.parent
    with gzip.open(truthfile,"rt") as f:
        truth = {r["read_id"]:(r["true_sample"],int(r["true_trim_end"]))
                 for r in csv.DictReader(f,delimiter="\t")}
    source = data/"reads.fastq"
    original = {k:(s,q) for k,s,q in records(source)}
    for tag,extra in [("baseline",[]),("quality",["--quality-odds","64"])]:
        out = run(binary,root,tag,source,data/"full16.fa",["--errors","1",*extra])
        stats = Counter()
        unseen = truth.copy()
        for p in out.glob("*.fastq"):
            label = p.name.removesuffix("_R1.fastq")
            for key, seq, qual in records(p):
                name, cut = unseen.pop(key)
                called = label not in ("unclassified","ambiguous")
                if name == "UNKNOWN":
                    stats["false_accept" if called else "unknown_rejected"] += 1
                elif name == label:
                    s,q = original[key]
                    assert (seq,qual) == (s[cut:],q[cut:])
                    stats["correct_trimmed"] += 1
                else:
                    stats["wrong" if called else "missed"] += 1
        assert not unseen
        print(tag,dict(stats))
        if tag == "quality":
            assert stats == {"correct_trimmed":94968,"unknown_rejected":5032}, stats
    fixture = a.barcode_six
    ids = {k for k,_,_ in records(fixture/"x_ambiguous.fastq")}
    assert len(ids)==17
    out = run(binary,root,"deletions",fixture/"x.fq",fixture/"adapter.fa",
              ["--errors","2","--indels","--quality-odds","64"])
    ambiguous = {k for k,_,_ in records(out/"ambiguous_R1.fastq")}
    assert ids <= ambiguous
    print("All 17 indistinguishable deletions remained ambiguous.")


if __name__ == "__main__":
    main()
