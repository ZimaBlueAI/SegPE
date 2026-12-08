"""Experimental offline policy replay; synthetic redundant end tags, not UDI or ordinary UMI.
Use independently observed tags only; never substitute truth labels for a missing tag.
"""
import csv, json, random, sys
from collections import Counter
from pathlib import Path

def load(path):
    rows = {}
    with path.open() as f:
        for header in f:
            key = header.strip()[1:].rsplit('/', 1)[0]
            seq = next(f).strip(); assert next(f).startswith('+'); qual = next(f).strip()
            assert key not in rows and len(seq) == len(qual)
            rows[key] = (seq, qual)
    return rows

def trust(left, right):
    # A layout must declare that both ends carry the SAME molecular tag.
    return bool(left and left == right and set(left) <= set('ACGT'))

def run(root):
    rng = random.Random(412787)
    donors = list(csv.reader((root/'labels.tsv').open(), delimiter='\t'))
    tags = {i: ''.join(rng.choices('ACGT', k=10)) for i in sorted({int(r[1]) for r in donors})}
    raw = [load(root/f'r{e}.fq') for e in (1,2)]
    policies = {p:[load(root/p/f'r{e}_unclassified.fastq') for e in (1,2)] for p in ('base','partial')}
    manifest = {r[0] for r in donors}; assert len(manifest)==len(donors) and all(set(d)==manifest for d in raw+policies['base']+policies['partial'])
    for case in ('clean','drop_or_sub','family_shared'):
        counts=Counter()
        for key,src,dst,n in donors:
            i,j,n=int(src),int(dst),int(n); a,b=tags[i],tags[j]
            if case=='family_shared':a,b=tags[i//4],tags[j//4]
            if case=='drop_or_sub':
                if i%10==0:b=''
                elif i%10==1:b=('A' if b[0]!='A' else 'C')+b[1:]
            take=trust(a,b); policy='partial' if take else 'base'; relation=key.split('_',1)[1]
            counts[relation+'_trusted']+=take
            for e in (0,1):
                s,q=raw[e][key]; want=(s[:n],q[:n]) if e==0 else (s,q)
                counts[relation+f'_R{e+1}_correct']+=policies[policy][e][key]==want
        print(case,json.dumps(counts,sort_keys=True))
if __name__=='__main__':run(Path(sys.argv[1]))
