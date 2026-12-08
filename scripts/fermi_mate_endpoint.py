"""Terminal witnesses from the opposite read's first 32 bases (including its UMI).
No trimmer supplies the witness. Distinguish molecular endpoint evidence from
confirmed adapter identity; unused reads are unlabelled, not clean negatives.
"""
from pathlib import Path
from collections import Counter
import sys,json
p=Path(sys.argv[1]);rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def load(path):
 d={}
 with path.open() as f:
  for h in f:
   k=h.split()[0][1:].removesuffix('/1').removesuffix('/2');s=next(f).strip();next(f);q=next(f).strip();assert len(q)==len(s),(path,k,len(q),len(s));assert k not in d,(path,k);d[k]=(s,q)
 return d
raw=[load(p/f'r{e}.fq') for e in (1,2)];tools={name:[load(p/pat.format(e)) for e in (1,2)] for name,pat in [('segpe','segpe/r{}_unclassified.fastq'),('fastp','fp{}.fq'),('cutadapt','cut{}.fq')]};out={};audit=open('witness.tsv','w');print('id\tend\tboundary\ttail\tsegpe\tfastp\tcutadapt',file=audit)
for end in (0,1):
 counts=Counter();motifs=Counter();scores={t:Counter() for t in tools};dis=Counter()
 for k,(s,q) in raw[end].items():
  mate,mq=raw[1-end][k];seed=rc(mate[:32]);i=s.find(seed);hit=i>=0 and s.find(seed,i+1)<0 and set(seed)<=set('ACGT') and min(map(ord,mq[:32]+q[i:i+32]))>=53;b=i+32;tail=s[b:] if hit else '';lens={t:len(v[end][k][0]) if k in v[end] else -1 for t,v in tools.items()};
  if lens['fastp']>=0 and lens['fastp']<len(s) and lens['segpe']==len(s):dis['fastp_only_vs_segpe']+=1;dis['with_witness']+=bool(hit and tail);dis['fastp_exact']+=bool(hit and tail and lens['fastp']==b)
  if not hit or not tail:continue
  counts['with_visible_tail']+=1;motifs[tail[:12]]+=1
  for t,n in lens.items():scores[t]['missing' if n<0 else 'exact' if n==b else 'over' if n<b else 'under']+=1
  print(k,end+1,b,tail,*lens.values(),sep='\t',file=audit)
 out['R'+str(end+1)]={'count':counts,'scores':scores,'top_tail12':motifs.most_common(6),'disagreement':dis}
audit.close();print(json.dumps(out));Path('results.json').write_text(json.dumps(out,indent=2))
