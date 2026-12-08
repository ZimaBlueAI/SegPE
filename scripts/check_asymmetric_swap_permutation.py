"""Frozen asymmetric panel: swap physical ends and permute mate identities separately."""
from pathlib import Path
from collections import Counter
import subprocess,sys
src=Path(sys.argv[1]).resolve();bins=list(map(lambda p:Path(p).resolve(),sys.argv[2:]));assert len(bins)==2
def fq(path):
 with path.open() as f:
  for h in f:
   s=next(f).strip();next(f);yield h.strip()[1:].rsplit('/',1)[0],s,next(f).strip()
a,b=[list(fq(src/f'r{i}.fq')) for i in [1,2]];assert len(a)==len(b)==2400
for swap,shuffle in [(True,False),(False,True),(True,True)]:
 d=Path(f'swap{int(swap)}_perm{int(shuffle)}');d.mkdir();truth={}
 with (d/'r1.fq').open('w') as f,(d/'r2.fq').open('w') as g:
  for i,(k,s,q) in enumerate(a):
   j=(i+412)%len(b) if shuffle else i;mate=b[j];assert (mate[0].split('_')[0]!=k.split('_')[0])==shuffle
   n=64 if '_adapter_' in k else len(s);pair=[(s,q,n),(mate[1],mate[2],len(mate[1]))];pair=pair[::-1] if swap else pair
   for e,(x,v,l) in enumerate(pair,1):
    [f,g][e-1].write(f'@{k}/{e}\n{x}\n+\n{v}\n');truth[k,e]=(x[:l],v[:l])
 for label,exe in zip(['base','partial'],bins):
  out=d/label;out.mkdir();subprocess.run([exe,'--five-art-fa',src/'empty.fa','--five-idx-fa',src/'empty.fa','--three-art-fa',src/'a.fa','--pe1-fastq',d/'r1.fq','--pe2-fastq',d/'r2.fq','--length-offset','0','--device','cpu','-n','1','-o',out],check=True);obs={}
  for e in (1,2):
   for k,s,q in fq(out/f'r{e}_unclassified.fastq'):
    assert (k,e) not in obs;obs[k,e]=(s,q)
  assert obs.keys()==truth.keys();print(d,label,[sum(obs[k,e]==truth[k,e] for k,_,_ in a) for e in [1,2]])
  if label=='base':base=obs
  else:print('changed ends',sum(base[k]!=v for k,v in obs.items()))
