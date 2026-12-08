from pathlib import Path
import csv,random
from split_repeated_molecular_tag import split,records
p=Path('.');r=random.Random(31713);want={};reasons=['equal','mismatch','invalid_base','short'];groups=['trusted','fallback','fallback','quarantine']
with open('one','w') as f,open('two','w') as g:
 for i in range(400):
  mode=i%4;t=''.join(r.choices('ACGT',k=10));u=[t,('A' if t[0]!='A' else 'C')+t[1:],'N'+t[1:],t[:5]][mode];expected=[]
  for e,(tag,out) in enumerate([(t,f),(u,g)],1):
   h=f'@p{i}/{e}';s=tag+('' if mode==3 and e==2 else ''.join(r.choices('ACGT',k=32+i%40)));q=''.join(chr(34+r.randrange(39)) for _ in s);k=0 if mode==3 else 10;out.write(f'{h}\n{s}\n+\n{q}\n');expected.append((h,s[k:],'+',q[k:],s[:10],q[:10]))
  want[str(i)]=expected
split(p/'one',p/'two',10,p/'out');rows=list(csv.DictReader(open('out/audit.tsv'),delimiter='\t'));assert len(rows)==400
for i,row in enumerate(rows):
 assert (row['ordinal'],row['name'],row['route'],row['reason'])==(str(i+1),'p'+str(i),groups[i%4],reasons[i%4]);
 for e,z in enumerate(want[str(i)],1):assert (row[f'tag{e}'],row[f'qtag{e}'])==z[4:]
for group in set(groups):
 for e in [1,2]:assert list(records(p/'out'/f'{group}-R{e}.fq'))==[want[str(i)][e-1][:4] for i in range(400) if groups[i%4]==group]
for case,data in [('order',Path('two').read_text().replace('@p5/2','@x/2')),('truncated',Path('two').read_text().rsplit('@',1)[0])]:
 Path(case).write_text(data)
 try:split(p/'one',p/case,10,p/(case+'out'))
 except ValueError:pass
 else:raise AssertionError(case)
 assert not (p/(case+'out')).exists()
print('400 pairs, 800 exact sequence/quality outputs; reason counts 100 each; two malformed pair-stream tests passed')
