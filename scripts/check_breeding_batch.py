"""Exercise batch-aware training and native two-segment inference on synthetic plates."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

from check_udi_truth import audit


def run(command, succeeds=True):
    result = subprocess.run(command, capture_output=True, text=True)
    if succeeds != (result.returncode == 0):
        raise RuntimeError(f"{command}: {result.stderr}")
    return result.stderr


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("binary", type=Path)
    ap.add_argument("out", type=Path)
    args = ap.parse_args()
    binary, root = args.binary.resolve(), args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    trainer = [sys.executable, "-B", Path(__file__).with_name("learn_panel.py")]
    codes = {"I1":{"A":"ACGTAACG","B":"TCGTATCC"}, "I2":{"A":"GCGTGACG","B":"CCGTATCC"}}
    common = ["--cohort","synthetic-HyperSeq-lot1"]
    samples = root/"samples.tsv"
    samples.write_text("".join(f"{s}\t.\t.\t.\t.\t{codes['I1'][s]}\t{codes['I2'][s]}\n" for s in ("A","B")))
    # Unequal input abundance is known before inference. No real breeding reads.
    truths, observations = {}, {}
    totals = {}
    for number in (1,2,3):
        plate = root/f"plate{number}"
        plate.mkdir()
        meta = dict(library_protocol="HyperSeq-synthetic", library_lot="lib1", platform="synthetic",
                    chemistry="synthetic", sequencing_lot="seq1", orientation="forward",
                    run=f"run{number}", plate=plate.name, individuals={s:f"{plate.name}-{s}" for s in ("A","B")})
        meta_file = plate/"metadata.json"
        meta_file.write_text(json.dumps(meta))
        count = 1000*number
        labels = ["UNKNOWN" if i%10 == 0 else "B" if i%10 == 1 else "A" for i in range(count)]
        for segment, panel in codes.items():
            panel_file = root/(segment+".panel.tsv")
            panel_file.write_text("".join(f"{s}\t{seq}\n" for s,seq in panel.items()))
            records = []
            for i,label in enumerate(labels):
                seq = panel.get(label,"TTTTTTTT")
                if label == "UNKNOWN" and i%20 == 0:
                    seq = panel["A"]
                    if segment == "I1":
                        seq = "C" + seq[1:]
                if label != "UNKNOWN" and i%7 == (1 if segment=="I1" else 2):
                    seq = ("T" if seq[0]!="T" else "A") + seq[1:]
                records.append((label,seq,"I"*8))
            controls = plate/(segment+".tsv")
            controls.write_text("".join("\t".join(r)+"\n" for r in records))
            base = [*common,"--segment",segment,"--panel",panel_file]
            batch = [*base,"--batch",plate.name,"--batch-metadata",meta_file,"--data",controls]
            snapshot = plate/(segment+".json")
            previous = ["--model",root/f"plate{number-1}"/(segment+".json")] if number>1 else []
            mode = "evaluate" if number==3 else "update"
            run([*trainer,mode,*batch,*previous,"--out",snapshot])
            if number == 2:
                run([*trainer,"export",*base,"--model",snapshot,"--out",root/(segment+".model.tsv")])
                run([*trainer,"update",*batch,"--model",snapshot,"--out",plate/"invalid.json"],False)
            if number == 3:
                leak = plate/"overlap.json"
                leak.write_text(json.dumps(dict(meta,individuals={"A":"plate1-A","B":"plate3-B"})))
                run([*trainer,"evaluate",*base,"--batch","reused-individual","--batch-metadata",leak,
                     "--data",controls,*previous,"--out",plate/"invalid.json"],False)
                observations[segment] = records
        if number==3:
            truths = {f"r{i}":s for i,s in enumerate(labels)}
    for segment in ("R1","I1","I2"):
        with (root/(segment+".fq")).open("w") as stream:
            for i,name in enumerate(truths):
                seq,q = ("ACGT"*10,"I"*40) if segment=="R1" else observations[segment][i][1:]
                stream.write(f"@{name}\n{seq}\n+\n{q}\n")
    inputs = root/"inputs.tsv"
    inputs.write_text("".join(f"{s}\t{s}.fq\tIUPAC\n" for s in ("R1","I1","I2")))
    command = [binary,"layout","--samples",samples,"--inputs",inputs,"--errors","1",
               "--quality-odds","4","--neighbor-odds","1"]
    for mode, order in (("phred",[]),("single",["I1"]),("dual",["I1","I2"]),
                        ("reverse",["I2","I1"]),("duplicate",["I1","I1"])):
        flags = ["--quality-cohort",common[1]] if order else []
        for s in order:
            flags += ["--quality-model",root/(s+".model.tsv")]
        dest = root/("out-"+mode)
        run([*command,*flags,"-o",dest],mode!="duplicate")
        if mode!="duplicate":
            totals[mode] = audit(dest,{"A","B"},truths)
    assert totals["dual"] == totals["reverse"]
    for output in (root/"out-dual").glob("*.fastq"):
        assert output.read_bytes() == (root/"out-reverse"/output.name).read_bytes()
    lines = (root/"I2.model.tsv").read_text().splitlines()
    assert lines[1].startswith("conditions\t")
    lines[1] = "conditions\t" + "0"*64
    mixed = root/"other-lot.tsv"
    mixed.write_text("\n".join(lines)+"\n")
    run([*command,"--quality-cohort",common[1],"--quality-model",root/"I1.model.tsv",
         "--quality-model",mixed,"-o",root/"out-mixed"],False)
    per_individual = {}
    for group in codes["I1"]:
        reads = (root/"out-dual"/(group+"_R1.fastq")).read_text().splitlines()[::4]
        per_individual["plate3-"+group] = {"known":sum(label == group for label in truths.values()),
                                          "correct":sum(truths[h[1:]] == group for h in reads)}
    totals["heldout_individuals"] = per_individual
    (root/"results.json").write_text(json.dumps(totals,indent=2))
    print(json.dumps(totals))


if __name__ == "__main__":
    main()
