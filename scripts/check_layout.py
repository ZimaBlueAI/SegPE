"""Integration checks for library layouts, reduced alphabets, synchronization and QC."""
import argparse
import gzip
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    root = Path(tempfile.mkdtemp(dir=args.output))
    exe = args.binary.resolve()

    def fq(file, reads):
        data = "".join(f"@{name}\n{seq}\n+\n{qual}\n" for name, seq, qual in reads).encode()
        (root/file).write_bytes(gzip.compress(data) if file.endswith(".gz") else data)

    def run(name, inputs, rows, flags=(), success=True):
        (root/"inputs.tsv").write_text(inputs, encoding="utf8")
        command = [exe, "layout", "--inputs", root/"inputs.tsv", "-o", root/name, *flags]
        if rows:
            (root/"samples.tsv").write_text(rows, encoding="utf8")
            command.extend(["--samples", root/"samples.tsv"])
        result = subprocess.run(command, capture_output=True)
        assert (result.returncode == 0) == success, result.stderr
        if not success:
            assert not (root/name).exists()
            return {}
        return dict(line.split("\t") for line in (root/name/"counts.tsv").read_text().splitlines()[1:])

    literal = [("r1", "AACGTG", "IIIIII"), ("r2", "CCGATC", "IIIIII"),
               ("r3", "GGCTAG", "IIIIII")]
    rows = "".join(f"{s}\t{c}\t.\t.\t.\t.\t.\n" for s,c in zip("abc",["AA","CC","GG"]))
    # A/C share one reduced-alphabet class; the second round separates them.
    # These manifest paths deliberately do not exist: inspect is panel-only.
    inspect_panel = root / "inspect-samples.tsv"
    inspect_panel.write_text("a\tAA\t.\t.\t.\t.\t.\nb\tCC\t.\t.\t.\t.\t.\n")
    inspect_inputs = root / "inspect-inputs.tsv"
    reduced = "R1\tmissing-mk.fq\tM=AC,K=GT\n"
    resolving = "R1\tmissing-ry.fq\tR=AG,Y=CT\n"

    def inspect(manifest, errors):
        inspect_inputs.write_text(manifest)
        result = subprocess.run([exe, "inspect", "--inputs", inspect_inputs,
                                 "--samples", inspect_panel, "--errors", str(errors)],
                                capture_output=True, text=True, check=True)
        header, *records = result.stdout.splitlines()
        assert header == "scenario\trecord\tsample\tcompetitor\tdistance"
        return records

    assert "full\tcollision\tb\ta\t0" in inspect(reduced, 0)
    resolved = inspect(reduced + resolving, 0)
    assert [r for r in resolved if r.startswith("full\t")] == [
        "full\tnearest\ta\tb\t2", "full\tnearest\tb\ta\t2"]
    assert "drop_round_2_R1\tcollision\tb\ta\t0" in resolved
    assert "drop_R1\tcollision\tb\ta\t0" in resolved
    assert "full\tnear\tb\ta\t2" in inspect(reduced + resolving, 1)

    manifest = ""
    for i, groups in enumerate([("AC","GT","MK"),("AG","CT","RY"),("AT","CG","WS")]):
        left,right,symbols=groups
        translated=[(name,"".join(symbols[0] if c in left else symbols[1] for c in seq),q)
                    for name,seq,q in literal]
        file=f"round{i}.fq.gz"
        fq(file,translated)
        manifest+=f"R1\t{file}\t{symbols[0]}={left},{symbols[1]}={right}\n"
        out=f"rounds{i+1}"
        counts=run(out,manifest,rows)
        if i==0:
            assert counts=={"ambiguous":"2","c":"1"}
            assert (root/out/"c_R1.fastq").read_text().splitlines()[1]=="MKMK"
        else:
            assert counts=={"a":"1","b":"1","c":"1"}
            for label,(_,seq,qual) in zip("abc",literal):
                assert (root/out/f"{label}_R1.fastq").read_text().splitlines()[1:]==[seq[2:],"+",qual[2:]]
    fq("bad.fq",[("other","MK","II")])
    run("desync",manifest+"R1\tbad.fq\tIUPAC\n",rows,success=False)
    fq("bad.fq",[("r1","MK","II")])
    run("length",manifest+"R1\tbad.fq\tIUPAC\n",rows,success=False)
    fq("bad.fq",[("r1","CCCCCC","IIIIII"),*literal[1:]])
    assert run("conflicting",manifest+"R1\tbad.fq\tIUPAC\n",rows)=={"conflict":"1","b":"1","c":"1"}

    # Three jointly required identity segments separated by a fixed linker and a mate boundary.
    rows="A\tAATGCC\t.\tGG\t.\t.\t.\nB\tAATGCC\t.\tTT\t.\t.\t.\nC\tAATGTT\t.\tTT\t.\t.\t.\n"
    fq("r1.fq",[(str(i)+"/1",code+"AGCT","I"*10) for i,code in enumerate(["AATGCC","AATGCC","AATGTT","AATGTT"])])
    fq("r2.fq",[(str(i)+"/2",code+"GCAT","I"*6) for i,code in enumerate(["GG","TT","TT","GG"])])
    pe="R1\tr1.fq\tIUPAC\nR2\tr2.fq\tIUPAC\n"
    assert run("paired",pe,rows)=={"A":"1","B":"1","C":"1","unclassified":"1"}
    for label in "ABC":
        for mate,payload in [(1,"AGCT"),(2,"GCAT")]:
            assert (root/"paired"/f"{label}_R{mate}.fastq").read_text().splitlines()[1]==payload

    # Keep a spatial CID and a mate suffix with their quality coordinates.
    # Both length and mean quality filters still use the classified payload.
    spatial = "slice\tAACG\t.\t.\tTT\t.\t.\n"
    spatial_inputs = "R1\tspatial-r1.fq\tIUPAC\nR2\tspatial-r2.fq\tIUPAC\n"
    fq("spatial-r1.fq", [("keep/1 lane", "AACGACTG", "!!!!IJLK"),
                        ("short/1 lane", "AACGA", "!!!!I")])
    fq("spatial-r2.fq", [("keep/2 lane", "AGCTTT", "MLKJ!!"),
                        ("short/2 lane", "AGCTTT", "MLKJ!!")])
    keep_flag = ["--keep-inline-barcodes", "--min-length", "4", "--min-mean-q", "30"]
    assert run("keep-inline", spatial_inputs, spatial, keep_flag) == {"lowquality": "1", "slice": "1"}
    for label, mate, expected in [
        ("slice", 1, b"@keep/1 lane\nAACGACTG\n+\n!!!!IJLK\n"),
        ("slice", 2, b"@keep/2 lane\nAGCTTT\n+\nMLKJ!!\n"),
        ("lowquality", 1, b"@short/1 lane\nAACGA\n+\n!!!!I\n"),
    ]:
        assert (root/"keep-inline"/f"{label}_R{mate}.fastq").read_bytes() == expected
    run("keep-inline-trim", spatial_inputs, spatial, [*keep_flag, "--trim-q", "15"], success=False)
    run("keep-inline-no-samples", spatial_inputs, None, keep_flag, success=False)

    # Retention changes only the output interval, not QC on the oriented payload.
    oriented = [
        ("pass", "slice", "ACTG", "IJLK", "!!!!"),
        ("short", "lowquality", "ACT", "IJK", "IIII"),
        ("low-q", "lowquality", "CATG", "::::", "KKKK"),
        ("simple", "lowcomplexity", "AAAA", "JKLI", "IIII"),
    ]
    rc = str.maketrans("ACGT", "TGCA")
    reverse_inputs = "R1:rc\treverse-r1.fq\tIUPAC\nR2:rc\treverse-r2.fq\tIUPAC\n"
    for keep in (False, True):
        output = f"reverse-inline-{keep}"
        flags = ["--min-length", "4", "--min-mean-q", "30", "--min-complexity", "1.1"]
        if keep:
            flags.append("--keep-inline-barcodes")
        expected = {}
        for mate in (1, 2):
            raw = []
            for read_id, label, payload, qual, barcode_q in oriented:
                header = f"{read_id}/{mate} lane"
                if mate == 1:
                    full, full_q = "AACG" + payload, barcode_q + qual
                else:
                    payload, qual = "GCAT", "MLKJ"
                    full, full_q = payload + "TT", qual + "KI"
                raw.append((header, full.translate(rc)[::-1], full_q[::-1]))
                seq, q = (full, full_q) if keep else (payload, qual)
                key = f"{label}_R{mate}.fastq"
                expected[key] = expected.get(key, b"") + f"@{header}\n{seq}\n+\n{q}\n".encode()
            fq(f"reverse-r{mate}.fq", raw)
        assert run(output, reverse_inputs, spatial, flags) == {
            "slice": "1", "lowquality": "2", "lowcomplexity": "1"}
        assert {p.name: p.read_bytes() for p in (root/output).glob("*.fastq")} == expected

    # Paired dual-index stream; I2 is exported reverse-complemented.
    fq("i1.fq",[(str(i),"AG","II") for i in range(4)])
    fq("i2.fq",[(str(i),v,"II") for i,v in enumerate(["TG","TG","GC","TT"])])
    rows="A\t.\t.\t.\t.\tAG\tCA\nB\t.\t.\t.\t.\tAG\tGC\n"
    assert run("indexes",pe+"I1\ti1.fq\tIUPAC\nI2:rc\ti2.fq\tIUPAC\n",rows)=={"A":"2","B":"1","unclassified":"1"}

    # Synthetic Hyper-seq-style inline barcode and IUPAC overhang; payload has independent truth.
    rows="crop\tACGTCCGTACTGCAACCCGGNNN\t.\t.\t.\t.\t.\n"
    fq("hyper.fq",[("ok","ACGTCCGTACTGCAACCCGGGAT"+"ACGT","I"*27)])
    assert run("hyper","R1\thyper.fq\tIUPAC\n",rows)=={"crop":"1"}
    assert (root/"hyper"/"crop_R1.fastq").read_text().splitlines()[1]=="ACGT"
    # A single internal deletion shifts the trim position; discarded inserted/deleted
    # bases must not change the payload or FASTQ quality coordinate.
    fq("gap.fq",[("g","ACTAGGCC","IIIIIIII")])
    assert run("indel","R1\tgap.fq\tIUPAC\n","A\tACGTAGG\t.\t.\t.\t.\t.\n",
               ["--errors","1","--indels"])=={"A":"1"}
    assert (root/"indel"/"A_R1.fastq").read_text().splitlines()[1:]==["CC","+","II"]
    fq("r1.fq",[("valid","TACGTAC","!IIIII!"),("q","ACGTAC","!!!!!!"),("rep","AAAAAA","IIIIII")])
    fq("r2.fq",[(name,"ACGTAC","IIIIII") for name in ["valid","q","rep"]])
    assert run("qc",pe,None,["--trim-q","10","--min-mean-q","20","--min-complexity","1.1","--discard-failed"])=={"reads":"1","lowquality":"1","lowcomplexity":"1"}
    assert (root/"qc"/"reads_R1.fastq").read_text().splitlines()==["@valid","ACGTA","+","IIIII"]
    assert (root/"qc"/"reads_R2.fastq").read_text().splitlines()==["@valid","ACGTAC","+","IIIIII"]
    assert len(list((root/"qc").glob("*.fastq")))==2
    # AAA and ACC are two substitutions apart. GGG has no close neighbor.
    local_rows = "".join(f"{label}\t{prefix}\t.\t.\t.\t.\t.\n"
                         for label, prefix in [("a", "AAA"), ("b", "ACC"), ("c", "GGG")])
    fq("local.fq", [(f"r{i}", s, "I"*len(s)) for i, s in enumerate(
        ["AAAT", "ACCT", "GGAT", "AACT", "GGNT", "G"])])
    local_inputs = "R1\tlocal.fq\tIUPAC\n"
    assert run("local", local_inputs, local_rows, ["--errors", "1", "--local-radius"]) == {
        "a": "1", "b": "1", "c": "1", "unclassified": "3"}
    assert (root/"local/c_R1.fastq").read_text().splitlines() == ["@r2", "T", "+", "I"]
    run("invalid-radius", local_inputs, local_rows, ["--errors", "2", "--local-radius"], success=False)
    assert not (root/"invalid-radius.partial").exists()
    # Train and load an observed barcode shared by two one-mismatch candidates.
    (root/"panel.tsv").write_text("a\tAAA\nb\tACC\nc\tGGG\n")
    for i in (0, 1):
        (root/f"ctrl{i}.tsv").write_text("a\tAAC\tIII\n"*48 +
            "UNKNOWN\tAAC\tIII\n" + "UNKNOWN\tGGA\tIII\n"*(1+i))
    aliases = root/"aliases.tsv"
    train = [sys.executable, Path(__file__).with_name("learn_barcode_aliases.py"),
             "--panel", root/"panel.tsv", "--cohort", "test", "--out", aliases, "--controls"]
    subprocess.run([*train, root/"ctrl0.tsv", root/"ctrl1.tsv"], check=True)
    flags = ["--barcode-aliases", aliases, "--alias-cohort", "test"]
    assert run("aliases", local_inputs, local_rows, flags) == {
        "a":"2", "b":"1", "unclassified":"3"}
    assert (root/"aliases/a_R1.fastq").read_text().splitlines()[4:] == ["@r3","T","+","I"]
    run("aliases-quality", local_inputs, local_rows, [*flags,"--errors","1","--quality-odds","64"])
    run("bad-cohort", local_inputs, local_rows, [*flags[:-1],"other"], success=False)
    run("bad-panel", local_inputs, local_rows.replace("GGG","GGT"), flags, success=False)
    run("double-correction", local_inputs, local_rows, [*flags,"--errors","1"], success=False)
    posterior = root/"background.tsv"
    subprocess.run([sys.executable, Path(__file__).with_name("learn_barcode_background.py"),
                    "--barcode-aliases", aliases, "--controls", root/"ctrl0.tsv", root/"ctrl1.tsv",
                    "--out", posterior], check=True)
    calibrated = [*flags,"--errors","1","--barcode-background",posterior,"--min-posterior","0.9"]
    assert (run("posterior", local_inputs, local_rows, calibrated)).get("a") == "1"
    assert (root/"posterior/a_R1.fastq").read_text().splitlines() == ["@r3","T","+","I"]
    run("bad-probability", local_inputs, local_rows, [*calibrated[:-1],"1.1"], success=False)
    controls = root/"heldout.tsv"
    controls.write_text("UNKNOWN\tAAC\tIII\n"*299)
    risk = [*calibrated[:-2], "--target-far", "0.01", "--negative-controls", controls]
    counts = run("far", local_inputs, local_rows, risk)
    assert counts.get("a", "0") == "0"
    summary = (root/"far/far-calibration.tsv").read_text().splitlines()[1].split("\t")
    assert summary[1:4] == ["299", "0", "0"]
    assert counts == run("frozen", local_inputs, local_rows, [*calibrated[:-1],summary[-1]])
    controls.write_text("UNKNOWN\tAAC\tIII\n"*298 + "a\tAAC\tIII\n")
    run("small-calibration", local_inputs, local_rows, risk, success=False)
    controls.write_text("UNKNOWN\tAAC\tII\n")
    run("bad-calibration", local_inputs, local_rows, risk, success=False)
    run("conflicting-thresholds", local_inputs, local_rows, [*risk,"--min-posterior","0.5"], success=False)

    confirm = root/"index.tsv"
    confirm.write_text("sample\tI2\na\tACG\nb\tTTA\nc\tGGC\n")
    repeated = [(f"r{i}", "AACT", "IIII") for i in range(5)]
    fq("confirm-r1.fq", repeated)
    fq("confirm-i2.fq", [(name, code, "I"*len(code)) for (name,_,_),code in
                         zip(repeated, ["CGT","TAA","CG","NGT","CGT"])])
    paired = "R1\tconfirm-r1.fq\tIUPAC\nI2:rc\tconfirm-i2.fq\tIUPAC\n"
    double = [*calibrated, "--confirm-index", confirm]
    assert run("confirmed", paired, local_rows, double) == {"a":"2","unclassified":"3"}
    assert (root/"confirmed/a_R1.fastq").read_text().splitlines() == [
        "@r0","T","+","I","@r4","T","+","I"]
    paired_risk = [*risk, "--confirm-index", confirm]
    controls.write_text("UNKNOWN\tAAC\tIII\tTTA\n"*299)
    assert run("paired-risk", paired, local_rows, paired_risk) == {"a":"2","unclassified":"3"}
    report = (root/"paired-risk/far-calibration.tsv").read_text().splitlines()
    assert report[1].split("\t")[3:] == ["0", "0.5", "R1+confirmation"]
    controls.write_text("UNKNOWN\tAAC\tIII\tACG\n"*299)
    assert run("paired-ties", paired, local_rows, paired_risk) == {"unclassified":"5"}
    controls.write_text("UNKNOWN\tAAC\tIII\tAAG\n"*299)
    assert run("paired-correct-risk", paired, local_rows, [*paired_risk, "--confirm-one-substitution"]) == {
        "unclassified":"5"}
    run("missing-confirmation", local_inputs, local_rows, risk, success=False)
    with controls.open("a") as f: f.write("UNKNOWN\tAAC\tIII\n")
    run("mixed-control-shape", paired, local_rows, paired_risk, success=False)
    fq("confirm-i2.fq", [(name, code, "I"*len(code)) for (name,_,_),code in
                         zip(repeated, ["CGA","TAA","CG","NGT","CAA"])])
    assert run("correct-index", paired, local_rows, [*double,"--confirm-one-substitution"]) == {
        "a":"1","unclassified":"4"}
    confirm.write_text("sample\tI2\na\tACG\nb\tAAA\nc\tGGC\n")
    run("overlapping-index", paired, local_rows, [*double,"--confirm-one-substitution"], success=False)
    confirm.write_text("sample\tI2\na\tACG\nb\tTTA\nc\tGGC\n")
    run("absent-index", local_inputs, local_rows, double, success=False)
    fq("confirm-i2.fq", [("other", "CGT", "III")])
    run("unsynced-index", paired, local_rows, double, success=False)
    confirm.write_text("sample\tI2\na\tACG\nb\tACG\nc\tGGC\n")
    run("duplicate-index", paired, local_rows, double, success=False)
    run("bounded-correction", local_inputs, local_rows,
        [*flags,"--errors","1","--quality-odds","64","--canonical-only-correction"])
    with aliases.open("a") as f:
        f.write("alias\tb\tAAC\n")
    run("duplicate-alias", local_inputs, local_rows, flags, success=False)
    print("All layout integration checks passed:",root)


if __name__=="__main__":
    main()
