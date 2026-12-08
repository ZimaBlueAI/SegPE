"""End-to-end regression for prefix routing + actual SegPE binaries (single-output layout)."""
import csv, random, subprocess, sys
from collections import Counter
from contextlib import ExitStack
from pathlib import Path
from split_repeated_molecular_tag import records, key, split

src, partial, base = [Path(arg).resolve() for arg in sys.argv[1:]]
rng = random.Random(227951); tags = [''.join(rng.choices('ACGT', k=10)) for _ in range(512)]
assert len(set(tags)) == len(tags)
truth = []; inputs = [records(src/f'r{e}.fq') for e in (1,2)]
with ExitStack() as stack:
    files = [stack.enter_context(open(f'tagged{e}.fq','w')) for e in (1,2)]
    for i,(name,left,right,n) in enumerate(csv.reader(stack.enter_context((src/'labels.tsv').open()),delimiter='\t')):
        t,u=tags[int(left)],tags[int(right)]; pair=[]
        if i%53==0:u='N'+u[1:]
        for e,(stream,out,tag) in enumerate(zip(inputs,files,(t,u)),1):
            h,s,p,_=next(stream);assert key(h,e)==name
            q=''.join(chr(44+(i+j*7+e)%30) for j in range(len(s)));raw=tag+s;v='J'*10+q
            if i%101==0 and e==2:raw,v=raw[:7],v[:7]
            out.write(f'{h}\n{raw}\n{p}\n{v}\n');bound=int(n) if e==1 else len(s)
            pair.append((h,raw,v,s[:bound],q[:bound],s,q))
        reason='short' if i%101==0 else 'invalid_base' if u.startswith('N') else 'equal' if t==u else 'mismatch'
        truth.append((name,reason,pair))
    assert all(next(stream,None) is None for stream in inputs)
split(Path('tagged1.fq'),Path('tagged2.fq'),10,Path('split'))
for route,exe in [('trusted',partial),('fallback',base)]:
    Path(route).mkdir();subprocess.run([exe,'--five-art-fa',src/'empty.fa','--five-idx-fa',src/'empty.fa','--three-art-fa',src/'a.fa','--pe1-fastq',f'split/{route}-R1.fq','--pe2-fastq',f'split/{route}-R2.fq','--length-offset','0','--device','cpu','-n','1','-o',route],check=True)
streams={(r,e):records(Path('split')/f'quarantine-R{e}.fq' if r=='quarantine' else Path(r)/f'{name}_unclassified.fastq') for r in ['trusted','fallback','quarantine'] for e in [1,2] for name in [f'{r}-R{e}'.lower()]}
# Output stem follows input file name; case is preserved by some builds.
for r in ['trusted','fallback']:
    for e in [1,2]:
        paths=list(Path(r).glob(f'*R{e}*fastq')) or list(Path(r).glob(f'*r{e}*fastq'));assert len(paths)==1,paths;streams[r,e]=records(paths[0])
counts=Counter(); seen=0
with ExitStack() as stack:
    audit=csv.DictReader(stack.enter_context(open('split/audit.tsv')),delimiter='\t');out=[stack.enter_context(open(f'ordered{e}.fq','w')) for e in (1,2)]
    for i,row in enumerate(audit):
        name,reason,pair=truth[i];route=row['route'];assert (row['ordinal'],row['name'],row['reason'])==(str(i+1),name,reason);counts[reason]+=1;seen+=1
        for e,(orig,raw,v,want,q,full,qual) in enumerate(pair,1):
            h,s,p,qs=next(streams[route,e]);assert h==orig;out[e-1].write(f'{h}\n{s}\n{p}\n{qs}\n')
            if route=='quarantine':assert (s,qs)==(raw,v)
            else:
                assert s==full[:len(s)] and qs==qual[:len(s)]; grade='exact' if (s,qs)==(want,q) else 'over' if len(s)<len(want) else 'under';counts[f'{route}_R{e}_{grade}']+=1
assert seen==len(truth)==1536 and all(next(s,None) is None for s in streams.values());print(dict(counts))
