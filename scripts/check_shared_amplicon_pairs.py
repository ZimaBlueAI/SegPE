"""Shared amplicon counterexamples. Same observed mates, opposite R1 truth."""
from pathlib import Path
from collections import Counter
import random,sys,subprocess,json
rng=random.Random(771217);a='AGATCGGAAGAGCTAGGCTA';rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1];dna=lambda n:''.join(rng.choices('ACGT',k=n));truth={}
Path('a.fa').write_text('>a\n'+a+'\n');Path('empty.fa').touch()
with open('r1.fq','w') as f,open('r2.fq','w') as g:
 for i in range(900):
  x=dna(64);n=6+i%3;t=a[:n];j=rng.randrange(n);t=t[:j]+rng.choice([v for v in 'ACGT' if v!=t[j]])+t[j+1:];r=x+t
  for geometry,m in [('trim',rc(x[-44:])),('keep',dna(12)+rc(r[-32:]))]:
   for origin in ('adapter','native'):
    k=f'{i}_{geometry}_{origin}';q='I'*len(r);truth[k,1]=(r[:64],q[:64]) if origin=='adapter' else (r,q);truth[k,2]=(m,'I'*44)
    f.write(f'@{k}/1\n{r}\n+\n{q}\n');g.write(f'@{k}/2\n{m}\n+\n'+('I'*44)+'\n')
outputs={}
for tag,exe in zip(('base','partial','fastp'),sys.argv[1:]):
 Path(tag).mkdir();paths=[Path(tag)/f'r{e}_unclassified.fastq' for e in (1,2)]
 if tag=='fastp':cmd=[exe,'-i','r1.fq','-I','r2.fq','-o',paths[0],'-O',paths[1],'--adapter_sequence',a,'--adapter_sequence_r2',a,'-Q','-L','-G','-w','1']
 else:cmd=[exe,'--five-art-fa','empty.fa','--five-idx-fa','empty.fa','--three-art-fa','a.fa','--pe1-fastq','r1.fq','--pe2-fastq','r2.fq','--length-offset','0','--device','cpu','-n','1','-o',tag]
 subprocess.run(cmd,check=True);obs={};c=Counter();delta=Counter()
 for e,p in enumerate(paths,1):
  with p.open() as fh:
   for h in fh:
    k=h.strip()[1:].rsplit('/',1)[0];s=next(fh).strip();next(fh);q=next(fh).strip();assert (k,e) not in obs;ok=(s,q)==truth[k,e];obs[k,e]=ok;g=k.split('_',1)[1] if e==1 else 'R2';c[g]+=ok
    if tag!='base' and ok!=outputs['base'][k,e]:delta[g+(' fixed' if ok else ' regressed')]+=1
 assert obs.keys()==truth.keys();outputs[tag]=obs;print(tag,json.dumps(c),json.dumps(delta))
