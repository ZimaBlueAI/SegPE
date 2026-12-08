"""Time single-core demultiplexing from process start to FASTQ close; independently score outputs."""
import argparse
import json
import os
from pathlib import Path
import statistics
import subprocess
import sys
import time
from check_quality import inputs, PAYLOAD, plate, metrics
from check_trained_acc import batch, measures, write_truth


def score(directory, records):
    pred = [None]*len(records)
    for file in directory.glob("*.fastq"):
        lab = file.stem.removesuffix("_R1")
        rejected = lab in {"unclassified","ambiguous"}
        label = -1 if rejected else int(lab.removeprefix("s"))
        with file.open() as f:
            for name,seq,plus,qual in zip(*[iter(f)]*4,strict=True):
                i = int(name.strip()[2:])
                assert pred[i] is None
                _,obs,q,_ = records[i]
                expected = (obs if rejected else "")+PAYLOAD
                expected_q = ("".join(chr(v+33) for v in q) if rejected else "")+"I"*len(PAYLOAD)
                assert seq.strip()==expected and qual.strip()==expected_q and plus.strip()=="+"
                pred[i]=label
    assert None not in pred
    return measures(metrics(records,pred))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    for p in ("old","new","controls","output"): ap.add_argument(p,type=Path)
    ap.add_argument("--cutadapt-path",type=Path)
    a=ap.parse_args()
    controls,root=a.controls.resolve(),a.output.resolve()
    root.mkdir(parents=True)
    conf=json.loads((controls/"scores.json").read_text())
    panel,_=plate(91571,0)
    records=batch(panel,1289101,150000)
    inputs(root,panel,records)
    write_truth(root/"truth.tsv",records)
    fasta=root/"barcodes.fa"
    fasta.write_text("".join(f">s{i}\n{c}\n" for i,c in enumerate(panel)))
    cmd={}
    balanced = conf["selected_args"]["balanced"].copy()
    if "--quality-model" in balanced:
        balanced[balanced.index("--quality-model")+1] = str(controls/"substitutions.tsv")
    for name,binary,options in [("before",a.old,["--errors","1","--quality-odds","64"]),
                                ("indexed",a.new,["--errors","1","--quality-odds","64"]),
                                ("trained",a.new,balanced)]:
        cmd[name]=[binary.resolve(),"layout","--inputs",root/"in.tsv","--samples",root/"samples.tsv",*options]
    env=os.environ.copy()
    if a.cutadapt_path: env["PYTHONPATH"]=str(a.cutadapt_path.resolve())
    version=subprocess.check_output([sys.executable,"-m","cutadapt","--version"],env=env,text=True).strip()
    times={k:[] for k in [*cmd,"cutadapt"]}
    results={}
    for rep in range(6):
        order=list(times)
        order=order[rep%4:]+order[:rep%4]
        if rep%2: order=order[::-1]
        for name in order:
            dest=root/f"{name}-{rep}"
            if name=="cutadapt":
                dest.mkdir()
                args=[sys.executable,"-m","cutadapt","--quiet","-j","1","--no-indels","-e","0.125",
                      "-g",f"^file:{fasta}","--untrimmed-output",dest/"unclassified.fastq",
                      "-o",dest/"{name}.fastq",root/"reads.fq"]
            else:
                args=[*cmd[name],"-o",dest]
            t=time.perf_counter()
            subprocess.run(args,check=True,env=env,capture_output=True)
            duration=time.perf_counter()-t
            if rep: times[name].append(duration)
            if rep==0: results[name]=score(dest,records)
    outputs=lambda d:{f.name:f.read_bytes() for f in d.glob("*") if f.is_file()}
    assert outputs(root/"before-0")==outputs(root/"indexed-0")
    report={"cutadapt_version":version,"n":len(records),"seconds":times,
            "medians":{k:statistics.median(t) for k,t in times.items()},"metrics":results}
    (root/"benchmark.json").write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))


if __name__=="__main__": main()
