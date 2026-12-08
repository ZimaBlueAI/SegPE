"""Partition paired FASTQ for a declared repeated 5-prime molecular tag (experimental).
Trusted and fallback streams have complete tag fields removed; short records go
intact to quarantine. Original order, tags and qualities are recorded in audit.tsv.
This is a preprocessing tool, not a general UMI or sample-index matcher.
"""
import argparse
import csv
from contextlib import ExitStack
from pathlib import Path
from tempfile import TemporaryDirectory
from itertools import zip_longest


def records(path):
    with path.open(encoding='ascii', newline='') as f:
        while (line := f.readline()):
            h = line.rstrip('\r\n'); seq, plus, qual = [f.readline().rstrip('\r\n') for _ in range(3)]
            if not h.startswith('@') or not h[1:].split() or not plus.startswith('+') or len(seq) != len(qual) or not seq:
                raise ValueError(f'malformed FASTQ record in {path}: {h}')
            yield h, seq, plus, qual


def key(h, end):
    token = h[1:].split()[0]
    if token.endswith(('/1','/2')):
        if not token.endswith('/'+str(end)):
            raise ValueError(f'wrong end: {h}')
        return token[:-2]
    return token


def split(r1, r2, length, dest):
    if length < 1 or dest.exists():
        raise ValueError('positive tag length and a new output directory required')
    with TemporaryDirectory(dir=dest.parent) as tmp:
        stage = Path(tmp)/'out'; stage.mkdir()
        with ExitStack() as files:
            outputs = {(g,e): files.enter_context((stage/f'{g}-R{e}.fq').open('w',encoding='ascii',newline='\n')) for g in ('trusted','fallback','quarantine') for e in (1,2)}
            audit = csv.writer(files.enter_context((stage/'audit.tsv').open('w',encoding='ascii',newline='')),delimiter='\t')
            audit.writerow(('ordinal','name','route','reason','tag1','tag2','qtag1','qtag2'))
            for ordinal,(a,b) in enumerate(zip_longest(records(r1),records(r2)),1):
                if a is None or b is None or key(a[0],1)!=key(b[0],2):
                    raise ValueError(f'unpaired record at {ordinal}')
                x,y=a[1][:length],b[1][:length]
                if min(len(a[1]),len(b[1]))<=length: route,reason,cut='quarantine','short',0
                elif set(x+y)-set('ACGT'): route,reason,cut='fallback','invalid_base',length
                elif x!=y: route,reason,cut='fallback','mismatch',length
                else: route,reason,cut='trusted','equal',length
                audit.writerow((ordinal,key(a[0],1),route,reason,x,y,a[3][:length],b[3][:length]))
                for e,(h,s,p,q) in enumerate((a,b),1):
                    outputs[route,e].write(f'{h}\n{s[cut:]}\n{p}\n{q[cut:]}\n')
        stage.rename(dest)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    for n in ('r1','r2','output'):p.add_argument(n,type=Path)
    p.add_argument('--repeated-prefix-length',type=int,required=True)
    a=p.parse_args();split(a.r1,a.r2,a.repeated_prefix_length,a.output)
