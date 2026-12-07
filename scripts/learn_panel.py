"""Incremental substitution calibration for independently labelled A/C/G/T barcode controls.

Each training/evaluation TSV has columns name, observed, quality (Phred+33),
without a header. Panel TSV has sample, barcode. UNKNOWN denotes a negative control.
"""
import argparse
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

BASES = "ACGT"


def rows(path):
    with path.open(encoding="utf8") as f:
        for line in f:
            if line.strip() and not line.startswith("#"):
                yield line.rstrip("\r\n").split("\t")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["update", "evaluate", "export"])
    for name in ["panel", "out"]:
        p.add_argument("--" + name, type=Path, required=True)
    p.add_argument("--data", type=Path)
    p.add_argument("--cohort", required=True, help="Protocol/platform/round combination")
    p.add_argument("--batch", help="Independent run or plate identifier")
    p.add_argument("--segment", choices=["R1-prefix","R1-suffix","R2-prefix","R2-suffix","I1","I2"],
                   help="Position zero in the training TSV corresponds to the start of this segment")
    p.add_argument("--model", type=Path)
    p.add_argument("--odds", type=float, default=20, help="Minimum winner-to-runner-up odds")
    a = p.parse_args()
    panel = {}
    for name, seq in rows(a.panel):
        if name == "UNKNOWN" or name in panel or not seq or set(seq)-set(BASES):
            p.error("invalid fixed-width A/C/G/T panel")
        panel[name] = seq
    if not panel or len(set(map(len,panel.values()))) != 1:
        p.error("supply equal-length barcodes")
    if not math.isfinite(a.odds) or a.odds <= 1:
        p.error("odds must exceed one")
    identity = hashlib.sha256(json.dumps(sorted(panel.items())).encode()).hexdigest()
    model = {"version":1, "cohort":a.cohort, "panel":identity, "batches":[], "files":[], "counts":{}}
    if a.model:
        model = json.loads(a.model.read_text(encoding="utf8"))
    if (model["version"],model["panel"],model["cohort"]) != (1,identity,a.cohort):
        p.error("model schema, cohort or panel differs")
    if a.mode == "export":
        if not a.model or not a.segment or not model["counts"] or not a.cohort or any(c in a.cohort for c in "\t\r\n"):
            p.error("export needs a trained --model, --segment and a single-field --cohort")
        lines = [f"segpe-substitutions-v1\t{a.cohort}\t{a.segment}\n"]
        lines.extend(f"barcode\t{name}\t{seq}\n" for name,seq in sorted(panel.items()))
        for key, values in sorted(model["counts"].items()):
            lines.append("\t".join(["count",*key.split("/"),*map(str,values)])+"\n")
        with a.out.open("x", encoding="utf8") as f:
            f.writelines(lines)
        return
    if not a.batch or not a.data:
        p.error("update and evaluate require --batch and --data")
    with a.data.open("rb") as f:
        digest = hashlib.file_digest(f,"sha256").hexdigest()
    if a.batch in model["batches"] or digest in model["files"]:
        p.error("batch or data file already used for training")
    counts = model["counts"]
    metrics = {"phred":Counter(), "learned":Counter()}
    known = 0
    for truth, obs, qual in rows(a.data):
        if (truth not in panel and truth!="UNKNOWN") or len(obs)!=len(next(iter(panel.values()))) or len(qual)!=len(obs) or set(obs)-set(BASES) or not all(33<=ord(q)<=126 for q in qual):
            p.error("invalid truth, observation or Phred+33 quality")
        if a.mode=="update":
            if truth=="UNKNOWN": continue
            known+=1
            for pos,(ref,b,q) in enumerate(zip(panel[truth],obs,qual)):
                key=f"{pos}/{ref}/{(ord(q)-33)//5}"
                counts.setdefault(key,[0]*4)[BASES.index(b)]+=1
            continue
        for method, report in metrics.items():
            scores=[]
            for name,seq in panel.items():
                ll=0.0
                for pos,(ref,b,q) in enumerate(zip(seq,obs,qual)):
                    phred=ord(q)-33
                    err=min(0.75,max(1e-8,10**(-phred/10)))
                    prob=1-err if ref==b else err/3
                    if method=="learned":
                        c=counts.get(f"{pos}/{ref}/{phred//5}",(0,0,0,0))
                        prob=(32*prob+c[BASES.index(b)])/(32+sum(c))
                    ll+=math.log(prob)
                scores.append((ll,name))
            # Explicit uniform unknown background; all candidates have equal prior weight.
            scores.append((-len(obs)*math.log(4),"UNKNOWN"))
            scores.sort(reverse=True)
            call=scores[0][1] if scores[0][0]-scores[1][0]>=math.log(a.odds) else "UNKNOWN"
            if truth=="UNKNOWN":
                report["unknown_rejected" if call=="UNKNOWN" else "unknown_accepted"]+=1
            else:
                report["correct" if call==truth else "missed" if call=="UNKNOWN" else "wrong_sample"]+=1
    if a.mode=="update":
        if not known: p.error("training requires independently labelled positive controls")
        model["batches"].append(a.batch)
        model["files"].append(digest)
        result=model
    else:
        result={"cohort":a.cohort,"batch":a.batch,"odds":a.odds,"training_batches":model["batches"],"metrics":metrics}
    with a.out.open("x",encoding="utf8") as f:
        json.dump(result,f,indent=2)
        f.write("\n")


if __name__=="__main__":
    main()
