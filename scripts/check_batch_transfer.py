"""Replay frozen dual-index callers on the archived near-neighbor truth set (WSL)."""
import json
from pathlib import Path
import random
import shutil
import statistics
import subprocess
import sys
import time

import bench_matched as bench
from bench_recall_matched import trial


def run():
    root, breeding, old = map(lambda p: Path(p).resolve(), sys.argv[1:])
    root.mkdir()
    binary = root/"segpe"
    shutil.copy2(breeding/"build/release/segpe",binary)
    pamld = root/"pheniqs"
    shutil.copy2(old/"pheniqs",pamld)
    frozen = {"learned": ["--errors","1","--quality-odds","4","--neighbor-odds","1"],
              "udi":["--errors","1","--udi-max-mismatch-q","10"],
              "pamld":json.loads((old/"frozen.json").read_text())["pheniqs-pamld"]}
    bench.dump(root/"frozen.json",frozen)
    data = root/"test"
    shutil.copytree(old/"test",data)
    info = json.loads((data/"manifest.json").read_text())
    for name,digest in info["fixture_sha256"].items():
        assert bench.digest(data/name)==digest, name
    sheets = [line.split("\t") for line in (data/"samples.tsv").read_text().splitlines()]
    trainer = Path(__file__).with_name("learn_panel.py").resolve()
    models = []
    # Generate independent training controls from the declared panel and error law.
    # No test observations or test labels enter the fitted counts.
    for segment, column in (("I1",5),("I2",6)):
        panel = root/(segment+".panel")
        panel.write_text("".join(f"{r[0]}\t{r[column]}\n" for r in sheets))
        rng = random.Random(86120+column)
        controls = root/(segment+".controls")
        with controls.open("w") as f:
            for _ in range(24000):
                r = rng.choice(sheets)
                seq = r[column]
                quality = "I"*len(seq)
                if rng.random() < (0.25 if segment=="I1" else 0.0625):
                    pos = rng.randrange(len(seq))
                    seq = seq[:pos]+rng.choice("ACGT".replace(seq[pos],""))+seq[pos+1:]
                    quality = quality[:pos]+"+"+quality[pos+1:]
                f.write(f"{r[0]}\t{seq}\t{quality}\n")
        snapshot, exported = root/(segment+".json"),root/(segment+".tsv")
        base = [sys.executable,"-B",str(trainer)]
        flags = ["--panel",str(panel),"--cohort","synthetic-transfer","--segment",segment]
        subprocess.run([*base,"update",*flags,"--batch","independent-controls","--data",controls,"--out",snapshot],check=True)
        subprocess.run([*base,"export",*flags,"--model",snapshot,"--out",exported],check=True)
        models.extend(["--quality-model",str(exported)])
    fixture = data,info,[r[5] for r in sheets],(data/"truth.bin").read_bytes()
    settings = {"phred":frozen["learned"],"trained":frozen["learned"]+models+["--quality-cohort","synthetic-transfer"],
                "udi":frozen["udi"],"pamld":frozen["pamld"]}
    result = {}
    for rep in range(4):
        names = list(settings)
        for name in names[rep:]+names[:rep]:
            is_pamld = name == "pamld"
            row = trial(root/f"{rep}-{name}",fixture,"pheniqs-pamld" if is_pamld else "segpe",
                        settings[name],str(pamld if is_pamld else binary),4)
            entry = result.setdefault(name,dict(accuracy=row["accuracy"],seconds=[]))
            assert entry["accuracy"] == row["accuracy"]
            if rep: entry["seconds"].append(row["seconds"])
    bench.dump(root/"quality.json",result)
    profile = root/"profile"
    profile.mkdir()
    for name in ("samples.tsv","I1.model.tsv","I2.model.tsv"):
        shutil.copy2(breeding/"replay"/name,profile/name)
    for kind in ("empty","full"):
        d = profile/kind
        d.mkdir()
        for s in ("R1","I1","I2"):
            dst = d/(s+".fq")
            if kind=="full": shutil.copy2(breeding/"speed"/dst.name,dst)
            else: dst.touch()
        shutil.copy2(breeding/"speed/inputs.tsv",d/"inputs.tsv")
    times = {}
    for rep in range(8):
        for kind in ("empty","full"):
            names = ["phred","local","archive"]
            for name in names[rep%3:]+names[:rep%3]:
                dest = profile/f"{rep}-{kind}-{name}"
                cmd = ["taskset","-c","4",binary,"layout","--samples",profile/"samples.tsv",
                       "--inputs",profile/kind/"inputs.tsv","--errors","1","--quality-odds","4",
                       "--neighbor-odds","1","-o",dest]
                if name!="phred":
                    where = profile if name=="local" else breeding/"replay"
                    cmd += ["--quality-cohort","synthetic-HyperSeq-lot1","--quality-model",where/"I1.model.tsv",
                            "--quality-model",where/"I2.model.tsv"]
                start=time.perf_counter()
                with (profile/f"{rep}-{kind}-{name}.log").open("w") as log:
                    subprocess.run(cmd,stdout=log,stderr=log,check=True)
                elapsed=time.perf_counter()-start
                if rep: times.setdefault(kind+"-"+name,[]).append(elapsed)
                if kind=="full" and name!="phred":
                    expected=json.loads((breeding/"speed/summary.json").read_text())["dual"]["hashes"]
                    assert {f.name:bench.digest(f) for f in dest.glob("*.fastq")}==expected
    bench.dump(root/"profile.json",{k:{"median":statistics.median(v),"seconds":v} for k,v in times.items()})


if __name__=="__main__":
    run()
