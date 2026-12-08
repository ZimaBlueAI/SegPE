"""Identical R1, counterfactual mate evidence; exact sequence + quality scoring."""
from pathlib import Path
from collections import Counter
import random,subprocess,sys,json
rng=random.Random(631017);a='AGATCGGAAGAGCTAGGCTA';rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1];truth={}
Path('empty.fa').touch();Path('a.fa').write_text('>adapter\n'+a+'\n')
with open('r1.fq','w') as f,open('r2.fq','w') as g:
 for i in range(600):
  x=''.join(rng.choices('ACGT',k=64));n=6+i%3;t=a[:n];kind='sub' if i%2 else 'exact'
  if kind=='sub':j=rng.randrange(n);t=t[:j]+rng.choice([c for c in 'ACGT' if c!=t[j]])+t[j+1:]
  raw=x+t;u=''.join(rng.choices('ACGT',k=len(raw)));qual=''.join(chr(50+rng.randrange(24)) for _ in raw)
  for origin,pay,paired in [('adapter',x,rc(x)+a[:n]),('native',raw,rc(raw))]:
   for evidence,mate in [('partial',rc(pay)[:44] if origin=='adapter' else u[:12]+rc(pay)[:32]),('partial_sub',rc(pay)[:44] if origin=='adapter' else u[:12]+rc(pay)[:32])]:
    if evidence=='partial_sub':mate=mate[:17]+('C' if mate[17]=='A' else 'A')+mate[18:]
    k=f'{i}_{origin}_{evidence}';truth[k]=(origin+'_'+kind+'_'+evidence,pay,qual[:len(pay)]);f.write(f'@{k}/1\n{raw}\n+\n{qual}\n');g.write(f'@{k}/2\n{mate}\n+\n'+('I'*len(mate))+'\n')
for name,binary in zip(('base','guard','fastp','no_adapter'),sys.argv[1:]):
 if name in ('fastp','no_adapter'):
  dest=Path('fp1.fq');cmd=[binary,'-i','r1.fq','-I','r2.fq','-o',str(dest),'-O','fp2.fq','--adapter_sequence',a,'--adapter_sequence_r2',a,'-Q','-L','-G','-w','1'];cmd.extend(['-j',name+'.json','-h',name+'.html']);
  if name=='no_adapter':del cmd[cmd.index('--adapter_sequence'):cmd.index('-Q')];cmd[cmd.index('-o')+1]='unconfigured1.fq';cmd[cmd.index('-O')+1]='unconfigured2.fq';dest=Path('unconfigured1.fq')
 else:
  Path(name).mkdir();dest=Path(name)/'r1_unclassified.fastq';cmd=[binary,'--five-art-fa','empty.fa','--five-idx-fa','empty.fa','--three-art-fa','a.fa','--pe1-fastq','r1.fq','--pe2-fastq','r2.fq','--length-offset','0','--device','cpu','-n','1','-o',name]
 subprocess.run(cmd,check=True);seen=set();c=Counter()
 with dest.open() as f:
  for h in f:
   k=h.strip()[1:].removesuffix('/1');assert k not in seen;seen.add(k);s=next(f).strip();next(f);q=next(f).strip();group,p,v=truth[k];c[group]+=int((s,q)==(p,v))
 assert seen==truth.keys();print(name,json.dumps(c,sort_keys=True))
