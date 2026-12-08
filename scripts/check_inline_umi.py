"""Run synthetic, byte-sensitive inline-UMI CLI checks in a new output directory."""
import argparse
import csv
from pathlib import Path
import subprocess


def fq(records):
    return ''.join(f'@{name}\n{seq}\n+\n{qual}\n' for name, seq, qual in records)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('binary', type=Path)
    ap.add_argument('output', type=Path)
    args = ap.parse_args()
    binary, root = args.binary.resolve(), args.output.resolve()
    root.mkdir(parents=True, exist_ok=False)
    tests = 0

    def run(name, flags=(), fail=None):
        nonlocal tests
        out = root / name
        cmd = [binary, 'layout', '--inputs', root/'inputs.tsv', '--samples', root/'samples.tsv',
               '--outdir', out, *flags]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if fail is None:
            assert r.returncode == 0, r.stderr
        else:
            assert r.returncode and fail in r.stderr and not out.exists(), r.stderr
        tests += 1
        return out

    def check(out, label, mate, expected):
        assert (out/f'{label}_{mate}.fastq').read_text() == fq(expected), (label, mate)

    def rows(out):
        with (out/'umi.tsv').open(newline='') as f:
            return list(csv.DictReader(f, delimiter='\t', quoting=csv.QUOTE_NONE))

    names = ['assigned', 'unknown', 'short', 'empty']
    r1 = [(n+'/1 note', s, q) for n,s,q in zip(names, ['NACG', 'CAGT', 'A', 'GT'], ['!#II','HJIK','J','#+'])]
    r2 = [(n+'/2 note','AG','KL') for n in names]
    for src, recs in [('R1',r1),('R2',r2),('I1',[(n,'AAAA','IIII') for n in names]),
                      ('I2',[(n,s,'IIII') for n,s in zip(names,['CCCC','GGGG','CCCC','CCCC'])])]:
        (root/f'{src}.fq').write_text(fq(recs))
    (root/'inputs.tsv').write_text(''.join(f'{s}\t{s}.fq\tIUPAC\n' for s in ('R1','R2','I1','I2')))
    (root/'samples.tsv').write_text('A\t.\t.\t.\t.\tAAAA\tCCCC\nB\t.\t.\t.\t.\tTTTT\tGGGG\n')
    option = ['--r1-umi-length','2']
    out = run('udi', option + ['--min-mean-q','30'])
    check(out,'A','R1',[(r1[0][0],'CG','II')]); check(out,'A','R2',r2[:1])
    check(out,'unclassified','R1',r1[1:2]); check(out,'unclassified','R2',r2[1:2])
    check(out,'lowquality','R1',[r1[2],(r1[3][0],'','')]); check(out,'lowquality','R2',r2[2:])
    assert [tuple(r.values()) for r in rows(out)] == [
        ('1','@assigned','A','ok','NA','!#','A','true'),
        ('3','@short','A','short','','','lowquality','true'),
        ('4','@empty','A','ok','GT','#+','lowquality','true')]
    out = run('discard', option + ['--discard-failed']); assert not list(out.glob('lowquality*'))
    assert [r['emitted'] for r in rows(out)] == ['true','false','false']
    out = run('legacy'); check(out,'A','R1',[r1[0], *r1[2:]]); assert not (out/'umi.tsv').exists()
    for src in ('R1', 'R2', 'I1', 'I2'):
        stream = root / f'{src}.fq'
        stream.write_text(stream.read_text().replace('@unknown', '@assigned'))
    run('duplicate-id', option, 'duplicate read ID')
    for src in ('R1', 'R2', 'I1', 'I2'):
        stream = root / f'{src}.fq'
        lines = stream.read_text().splitlines(keepends=True)
        lines[4] = lines[4].replace('@assigned', '@unknown')
        stream.write_text(''.join(lines))
    (root/'R2.fq').write_text(fq(r2[:-1])); run('missing-mate',option,'stream lengths differ')
    (root/'R2.fq').write_text(fq([('wrong/2','AG','KL'), *r2[1:]])); run('wrong-id',option,'unsynchronized read ID')
    (root/'inputs.tsv').write_text('R1\tR1.fq\tIUPAC\n')
    (root/'samples.tsv').write_text('spot\tAC\tGG\t.\t.\t.\t.\n')
    spatial = [('s','ACGTCTGG','II!#!JII'), ('short','ACTGG','IIIII')]
    (root/'R1.fq').write_text(fq(spatial)); out=run('spatial',option+['--trim-q','20'])
    check(out,'spot','R1',[('s','T','J')]); check(out,'lowquality','R1',spatial[1:])
    assert [(r['status'],r['umi'],r['qual']) for r in rows(out)] == [('ok','GT','!#'),('short','','')]
    out=run('retained',option+['--keep-inline-barcodes']); check(out,'spot','R1',spatial[:1]); check(out,'lowquality','R1',spatial[1:])
    assert rows(out)[0]['umi']=='GT'
    run('zero',['--r1-umi-length','0'],'invalid value')
    print(f'{tests} real CLI invocations passed in {root}')


if __name__ == '__main__':
    main()
