"""Validate protocol-specific training and select an operating point on separate controls."""
import argparse
import json
from pathlib import Path
import random
import subprocess
import sys
from check_quality import BASES, inputs, plate, run

COHORT = "library-A/chemistry-A/R1"


def batch(codes, seed, n, drift=False):
    rng = random.Random(seed)
    records = []
    for _ in range(n):
        label = rng.randrange(len(codes))
        seq = list(codes[label])
        mate = codes[label ^ 1]
        differing = [i for i,b in enumerate(seq) if b != mate[i]]
        unknown = rng.random() < .2
        if unknown:
            pos = rng.randrange(len(seq))
            seq[pos] = rng.choice(BASES.replace(seq[pos], ""))
        # Each molecule uses the same fixed protocol rule. Quality is sampled
        # before the systematic and Phred-dependent errors, regardless of label.
        q = tuple(rng.randrange(8,17) if rng.random()<.08 else rng.randrange(35,40) for _ in seq)
        j = differing[int(drift)]
        if label % 2 == int(drift) and rng.random()<.32:
            seq[j] = mate[j]
        for pos,v in enumerate(q):
            if rng.random() < 10**(-v/10):
                seq[pos] = rng.choice(BASES.replace(seq[pos],""))
        records.append((-1 if unknown else label,"".join(seq),q,"unknown" if unknown else "known"))
    return records


def write_truth(path, records):
    with path.open("w") as f:
        for lab,seq,qs,_ in records:
            name = "UNKNOWN" if lab < 0 else f"s{lab}"
            f.write(f"{name}\t{seq}\t{''.join(chr(q+33) for q in qs)}\n")


def measures(m):
    return dict(m, acc=(m["correct_trimmed"]+m["unknown"]-m["false_accept"])/(m["known"]+m["unknown"]),
                recall=m["correct_trimmed"]/m["known"], far=m["false_accept"]/m["unknown"])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("binary",type=Path)
    ap.add_argument("out",type=Path)
    args = ap.parse_args()
    binary,root = args.binary.resolve(),args.out.resolve()
    root.mkdir(parents=True)
    codes,_ = plate(91571,0)
    panel = root/"barcode.tsv"
    panel.write_text("".join(f"s{i}\t{c}\n" for i,c in enumerate(codes)))
    script = Path(__file__).with_name("learn_panel.py").resolve()
    common = [sys.executable,"-B",str(script)]
    base = ["--panel",panel,"--cohort",COHORT]
    previous = []
    for number,seed in enumerate([77813,31907]):
        truth = root/f"train{number}.tsv"
        write_truth(truth,batch(codes,seed,15000))
        snap = root/f"train{number}.json"
        subprocess.run([*common,"update",*base,"--batch",f"plate{number}","--data",truth,
                        "--out",snap,*previous],check=True)
        previous = ["--model",snap]
    exported = root/"substitutions.tsv"
    subprocess.run([*common,"export",*base,*previous,"--out",exported,"--segment","R1-prefix"],check=True)
    models = {"exact":["--errors","0"], "distance":["--errors","1"],
              "phred64":["--errors","1","--quality-odds","64"]}
    for trained in (False,True):
        for uniform in (4,64):
            for near in (0,.25,1,1.5,2,2.5,3,4,6,16):
                flags = ["--errors","1","--quality-odds",str(uniform)]
                if near: flags += ["--neighbor-odds",str(near)]
                if trained: flags += ["--quality-model",exported,"--quality-cohort",COHORT]
                models[f"{'learned' if trained else 'phred'}-{uniform}-{near}"] = flags
    out = {}
    for tag,seed in [("validation",60371),("holdout",91817),("drift",26783)]:
        records = batch(codes,seed,18000,drift=tag=="drift")
        d=root/tag
        d.mkdir()
        inputs(d,codes,records)
        write_truth(d/"truth.tsv",records)
        use = list(models) if tag=="validation" else list(dict.fromkeys(
            ["exact","distance","phred64",out["best_untrained"],out["best_acc"],out["balanced"],out["low_far"]]))
        stats = {k:measures(run(binary,d,records,k,models[k])[0]) for k in use}
        out[tag]=stats
        if tag=="validation":
            # Primary objective: end-to-end template accuracy. Also freeze a
            # stricter setting subject to the earlier 1% unknown acceptance goal.
            best = lambda keys:max(keys,key=lambda k:(stats[k]["acc"],stats[k]["recall"],-stats[k]["far"]))
            out["best_acc"]=best(use)
            out["best_untrained"]=best(k for k in use if not k.startswith("learned"))
            out["balanced"]=best(k for k in use if stats[k]["far"]<=stats["phred64"]["far"])
            allowed=[k for k in use if stats[k]["far"]<=.01]
            out["low_far"]=best(allowed) if allowed else "exact"
        if tag=="holdout":
            # Wrong cohort or changed barcode must fail before publishing output.
            flags=["--quality-odds","4","--quality-model",str(exported),"--quality-cohort",COHORT]
            for reason in ("cohort","barcode"):
                rows=d/"samples.tsv"
                badflags=flags.copy()
                if reason=="cohort": badflags[-1]="another-protocol"
                else:
                    rows=d/"other.tsv"
                    rows.write_text((d/"samples.tsv").read_text().replace(codes[0],codes[1]))
                dest=d/("bad-"+reason)
                cmd=[binary,"layout","--inputs",d/"in.tsv","--samples",rows,"-o",dest,*badflags]
                result=subprocess.run(cmd,capture_output=True)
                assert result.returncode and not dest.exists(),reason
    out["selected_args"]={k:[str(v) for v in models[out[k]]] for k in ("best_untrained","best_acc","balanced","low_far")}
    (root/"scores.json").write_text(json.dumps(out,indent=2))
    print({k:out[k] for k in ("best_untrained","best_acc","balanced","low_far")})
    for tag in ("holdout","drift"):
        print(tag)
        for name,s in out[tag].items():
            print(name,*(round(s[k],4) for k in ("acc","recall","far")),s["wrong_sample"])


if __name__=="__main__":
    main()
