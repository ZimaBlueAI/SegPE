"""Full CLI stress replay: pre-generated insert boundaries, independent quality coordinates."""
import random,subprocess,sys,json
from pathlib import Path
from collections import Counter,defaultdict
A='AGATCGGAAGAGCTAGGCTA';rng=random.Random(20261128)
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def mutate(s,i):return s[:i]+('C' if s[i]=='A' else 'A')+s[i+1:]
def run(binary):
 truth={};files=[open('R1.fq','w'),open('R2.fq','w')];Path('empty.fa').touch();Path('adapter.fa').write_text('>a\n'+A+'\n');Path('out').mkdir()
 for mode in ('asymmetric','mate_sub','tail_sub','repeat','unrelated_tail','unrelated_clean'):
  for k in range(300):
   n=(24,40,64)[k%3];a=''.join(rng.choices('ACGT',k=n));a=a[:6]+A[:8]+a[14:] if mode!='repeat' else 'AC'*(n//2);b=rc(a);b=mutate(b,10) if mode=='mate_sub' else ''.join(rng.choices('ACGT',k=n)) if mode.startswith('unrelated') else b
   tails=(0,0) if mode=='unrelated_clean' else ((1,6),(6,2),(14,1))[k%3]
   for end,(payload,tail) in enumerate(zip((a,b),tails),1):
    raw=payload+A[:tail];raw=mutate(raw,n) if end==1 and mode=='tail_sub' else raw;qual=''.join(chr(33+(k+7*i+end)%41) for i in range(len(raw)));name=f'{mode}_{k}/{end}';truth[name]=(mode,payload,qual[:n]);files[end-1].write(f'@{name}\n{raw}\n+\n{qual}\n')
 for f in files:f.close()
 subprocess.run([binary,'--five-art-fa','empty.fa','--five-idx-fa','empty.fa','--three-art-fa','adapter.fa','--pe1-fastq','R1.fq','--pe2-fastq','R2.fq','--length-offset','0','--device','cpu','-n','1','-o','out'],check=True);counts=defaultdict(Counter)
 for p in Path('out').glob('*.fastq'):
  with p.open() as f:
   for h in f:
    name=h.split()[0][1:];s=next(f).strip();next(f);q=next(f).strip();mode,pay,qual=truth.pop(name);cat='exact' if (s,q)==(pay,qual) else 'over' if pay.startswith(s) and len(s)<len(pay) else 'under' if s.startswith(pay) and len(s)>len(pay) else 'other';counts[mode][cat]+=1
 for m,_,_ in truth.values():counts[m]['missing']+=1
 print(json.dumps(counts,indent=2))
if __name__=='__main__':run(sys.argv[1])
