"""Labelled synthetic insert families. Donor always comes from a defined fragment."""
from pathlib import Path
from collections import Counter
import random,json,subprocess,sys
rng=random.Random(808715);dna=lambda n:''.join(rng.choices('ACGT',k=n));rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1];a='AGATCGGAAGAGCTAGGCTA';P=Path;P('a.fa').write_text('>a\n'+a+'\n');P('empty.fa').touch();rows=[]
for family in range(128):
 x=dna(64);n=6+family%3;t=a[:n];j=rng.randrange(n);t=t[:j]+rng.choice([b for b in 'ACGT' if b!=t[j]])+t[j+1:]
 for v in range(4):
  y=list(x);j=27+v;y[j]=rng.choice([b for b in 'ACGT' if b!=y[j]]);core=''.join(y);frag=core if v%2==0 else core+t+dna(12);r=(frag+t)[:64+n];rows.append((r,rc(frag[-44:]),min(len(frag),len(r))))
truth={};manifest=[]
with open('r1.fq','w') as f,open('r2.fq','w') as g:
 for i,(r,m,n) in enumerate(rows):
  for rel,j in [('correct',i),('sibling',(i//4)*4+(i+1)%4),('unrelated',(i+5)%len(rows))]:
   k=f't{i}_{rel}';mate=rows[j][1];truth[k]=(rel+('_adapter' if n<len(r) else '_native'),r[:n],mate);manifest.append(f'{k}\t{i}\t{j}\t{n}');f.write(f'@{k}/1\n{r}\n+\n'+len(r)*'I'+'\n');g.write(f'@{k}/2\n{mate}\n+\n'+len(mate)*'I'+'\n')
P('labels.tsv').write_text('\n'.join(manifest)+'\n');P('fragments.tsv').write_text('\n'.join(f'{i}\t{i//4}\t{r}\t{m}\t{n}' for i,(r,m,n) in enumerate(rows))+'\n')
for tag,exe in zip(['base','partial','fastp'],sys.argv[1:]):
 P(tag).mkdir();o=[P(tag)/f'r{e}_unclassified.fastq' for e in [1,2]];cmd=[exe,'-i','r1.fq','-I','r2.fq','-o',o[0],'-O',o[1],'--adapter_sequence',a,'--adapter_sequence_r2',a,'-Q','-L','-G','-w','1'] if tag=='fastp' else [exe,'--five-art-fa','empty.fa','--five-idx-fa','empty.fa','--three-art-fa','a.fa','--pe1-fastq','r1.fq','--pe2-fastq','r2.fq','--length-offset','0','--device','cpu','-n','1','-o',tag];subprocess.run(cmd,check=True);c=Counter()
 for e,p in enumerate(o,1):
  seen=set()
  with p.open() as f:
   for h in f:
    k=h.strip()[1:].rsplit('/',1)[0];assert k not in seen;seen.add(k);s=next(f).strip();next(f);q=next(f).strip();label=truth[k][0] if e==1 else 'R2';want=truth[k][e];c[label]+=int((s,q)==(want,'I'*len(want)))
  assert seen==truth.keys()
 print(tag,json.dumps(c,sort_keys=True))
