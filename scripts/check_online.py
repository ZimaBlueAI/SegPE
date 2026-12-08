"""Verify panel inspection, exact cache replay and supervised updates on synthetic controls."""
import argparse
import itertools
import random
import json
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    root=Path(tempfile.mkdtemp(dir=a.output)).resolve()
    inputs=root/"inputs.tsv"
    samples=root/"samples.tsv"
    def command(mode):
        return [a.binary.resolve(),mode,"--inputs",inputs,"--samples",samples]
    samples.write_text("A\tAA\t.\t.\t.\t.\t.\nC\tCC\t.\t.\t.\t.\t.\n")
    inputs.write_text("R1\tr1.fq\tM=AC,K=GT\nR1\tr2.fq\tR=AG,Y=CT\n")
    text=subprocess.check_output(command("inspect"),text=True)
    assert "drop_round_2_R1\tcollision\tC\tA\t0" in text
    assert "full\tnearest\tA\tC\t2" in text
    assert "R1_prefix_loss_2\tcollision\tC\tA\t0" in text
    inputs.write_text("R1\tr1.fq\tIUPAC\n")
    codes=["".join(x) for x in itertools.product("ACGT",repeat=4)][:96]
    samples.write_text("".join(f"S{i}\t{x}\tGGA\t.\t.\t.\t.\n" for i,x in enumerate(codes)))
    with (root/"r1.fq").open("w") as f:
        for i in range(30000):
            seq=(codes[i%96] if i%11 else "TTTT")+"TACGT"+"GGA"
            f.write(f"@r{i}\n{seq}\n+\n{'I'*len(seq)}\n")
    times={0:[],1024:[]}
    for rep in range(3):
        for n in ([0,1024] if rep%2==0 else [1024,0]):
            out=root/f"run-{rep}-{n}"
            t=time.perf_counter()
            subprocess.run(command("layout")+["--errors","1","--online-cache",str(n),"-o",out],check=True)
            times[n].append(time.perf_counter()-t)
        base=root/f"run-{rep}-0"
        cached=root/f"run-{rep}-1024"
        assert {f.name:f.read_bytes() for f in base.iterdir()}=={f.name:f.read_bytes() for f in cached.iterdir() if f.name!="online.tsv"}
        hits,misses,_=map(int,(cached/"online.tsv").read_text().splitlines()[1].split())
        assert hits+misses==30000 and misses==97
    # Fixed ground truth for unknowns close to accepted labels, a deletion, a projected
    # collision, and payload-only disagreement between rounds.
    samples.write_text("A\tAACGT\t.\t.\t.\t.\t.\nB\tCCATG\t.\t.\t.\t.\t.\n")
    seqs=["AACGTAG","AAGGTAG","ACGTAG"]
    (root/"r1.fq").write_text("".join(f"@{i}\n{s}\n+\n{'I'*len(s)}\n" for i,s in enumerate(seqs)))
    subprocess.run(command("layout")+["-o",root/"strict"],check=True)
    assert (root/"strict"/"unclassified_R1.fastq").read_text().splitlines()[::4]==["@1","@2"]
    subprocess.run(command("layout")+["--errors","1","--indels","-o",root/"rescue"],check=True)
    assert "@2\nAG\n+\nII" in (root/"rescue"/"A_R1.fastq").read_text()
    assert "@1\n" in (root/"rescue"/"A_R1.fastq").read_text() # Known failure: one-edit unknown admitted.
    inputs.write_text("R1\tr1.fq\tIUPAC\nR1\tr2.fq\tIUPAC\n")
    (root/"r1.fq").write_text("@x\nAACGTTA\n+\nIIIIIII\n")
    (root/"r2.fq").write_text("@x\nAACGTTC\n+\nIIIIIII\n")
    subprocess.run(command("layout")+["-o",root/"conflict"],check=True)
    assert (root/"conflict"/"counts.tsv").read_text().splitlines()[1]=="conflict\t1"

    # The indel path inspects extra flank bases and the two trim spans must fit.
    # Change payload length, boundary bases, and quality while reusing nominal barcodes.
    rng=random.Random(926)
    inputs.write_text("R1\tr1.fq\tIUPAC\n")
    samples.write_text("A\tAACGT\tGGA\t.\t.\t.\t.\nB\tCACGT\tGGT\t.\t.\t.\t.\n")
    with (root/"r1.fq").open("w") as f:
        for i in range(2000):
            seq=rng.choice(["AACGT","ACGT","CATGT","AACG","AACNT"])+rng.choice(["","A","G","GA","TTTT"])+rng.choice(["GG","GGA","GGT"])
            q=rng.choice(["I","!"])*len(seq)
            f.write(f"@x{i}\n{seq}\n+\n{q}\n")
    for n in [0,4096]:
        subprocess.run(command("layout")+["--errors","2","--indels","--min-mean-q","15","--online-cache",str(n),"-o",root/f"gap{n}"],check=True)
    assert {f.name:f.read_bytes() for f in (root/"gap0").iterdir()}=={f.name:f.read_bytes() for f in (root/"gap4096").iterdir() if f.name!="online.tsv"}

    panel=root/"controls-panel.tsv"
    panel.write_text("A\tAACGTA\nB\tCACGTC\n")
    learner=[sys.executable,Path(__file__).with_name("learn_panel.py").resolve()]
    def learn(mode,batch,data,output,model=None):
        cmd=learner+[mode,"--panel",panel,"--cohort","synthetic","--batch",batch,"--data",data,"--out",output]
        if model: cmd+=["--model",model]
        return subprocess.run(cmd,capture_output=True)
    model=None
    for i in (1,2):
        data=root/f"plate{i}"
        data.write_text("A\tCACGTA\tIIIIII\n"*(50+i)+"A\tAACGTA\tIIIIII\n"*200+"B\tCACGTC\tIIIIII\n"*250)
        snapshot=root/f"model{i}.json"
        assert learn("update",str(i),data,snapshot,model).returncode==0
        model=snapshot
    assert learn("update","duplicate",data,root/"duplicate",model).returncode!=0
    holdout=root/"holdout"
    holdout.write_text("A\tCACGTA\tIIIIII\n"*10+"A\tAACGTA\tIIIIII\n"*40+"B\tCACGTC\tIIIIII\n"*50+"UNKNOWN\tTTTTTT\tIIIIII\n"*50)
    report=root/"evaluation.json"
    assert learn("evaluate","holdout",holdout,report,model).returncode==0
    metrics=json.loads(report.read_text())["metrics"]
    assert metrics["learned"]["correct"]>metrics["phred"]["correct"]
    shifted=root/"shifted-controls"
    shifted.write_text(holdout.read_text()+"UNKNOWN\tCACGTA\tIIIIII\n"*5)
    challenge=root/"close-negative.json"
    assert learn("evaluate","close-negative",shifted,challenge,model).returncode==0
    negative_metrics=json.loads(challenge.read_text())["metrics"]
    assert negative_metrics["learned"]["unknown_accepted"]==5
    assert negative_metrics["phred"].get("unknown_accepted",0)==0
    print("cache median seconds", {n:round(statistics.median(v),4) for n,v in times.items()}, "hits/misses",hits,misses)
    print("synthetic controls",metrics,"artifacts",root)
    print("near-negative challenge",negative_metrics)

if __name__=="__main__":
    main()
