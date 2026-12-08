"""Independent four-stream CLI fixture. Run in a fresh output directory."""
from pathlib import Path
import csv,subprocess,sys
panel=[('red','AACCGGTT','AACCTTGG'),('blue','TTGGCCAA','TTAAGGCC')]
def rc(s):return s.translate(str.maketrans('ACGT','TGCA'))[::-1]
def fq(p,rows):Path(p).write_text(''.join(f'@{i}\n{s}\n+\n{q}\n' for i,s,q in rows))
def parse(p):
 l=p.read_text().splitlines();assert len(l)%4==0;return [(l[i][1:],l[i+1],l[i+3]) for i in range(0,len(l),4)]
def run(binary):
 Path('samples.tsv').write_text(''.join('\t'.join([s,'.','.','.','.',a,b])+'\n' for s,a,b in panel));Path('inputs.tsv').write_text('R1\tR1.fq\tIUPAC\nR2\tR2.fq\tIUPAC\nI1\tI1.fq\tIUPAC\nI2:rc\tI2.fq\tIUPAC\n');streams=[[] for _ in range(4)];expect={}
 for n in range(120):
  label,a,b=panel[n%2];mode=(n//2)%5;aq='I'*8
  if mode in (1,2):a=('C' if a[0]!='C' else 'A')+a[1:];aq=('!' if mode==1 else 'I')+'I'*7
  if mode==3:b=panel[1-n%2][2]
  if mode==4:a='G'*8
  id=f'joint{n}';umi=['ACGT','TGCA','CGAT'][n%3];payload='GATTACA';uq='!5?I';pq='I9:;<=>';mate='CCGATT';mq='?!I678';out=label if mode in (0,1) else 'unclassified';expect[id]=(out,umi,uq,payload,pq,mate,mq)
  for st,(seq,qual) in zip(streams,[(umi+payload,uq+pq),(mate,mq),(a,aq),(rc(b),'I'*8)]):st.append((id,seq,qual))
 for name,st in zip(('R1','R2','I1','I2'),streams):fq(name+'.fq',st)
 subprocess.run([binary,'layout','--inputs','inputs.tsv','--samples','samples.tsv','--errors','1','--udi-max-mismatch-q','10','--r1-umi-length','4','-o','result'],check=True)
 for mate in (1,2):
  seen=set()
  for p in Path('result').glob(f'*_R{mate}.fastq'):
   label=p.name.split('_R')[0]
   for i,seq,q in parse(p):
    out,u,uq,pay,pq,m,mq=expect[i];assert i not in seen and out==label,(i,label,out);seen.add(i);assert (seq,q)==(((u+pay,uq+pq) if out=="unclassified" else (pay,pq)) if mate==1 else (m,mq)),(i,seq,q)
  assert seen==expect.keys()
 assigned={i:v for i,v in expect.items() if v[0]!='unclassified'}
 with Path('result/umi.tsv').open() as f:
  rows=list(csv.DictReader(f,delimiter='\t'));assert len(rows)==len(assigned) and {r['read_id'] for r in rows}=={'@'+i for i in assigned}
  for r in rows:
   label,u,uq,*_=assigned[r['read_id'][1:]];assert (r['sample'],r['status'],r['umi'],r['qual'],r['output_label'],r['emitted'])==(label,'ok',u,uq,label,'true')
 print('120 templates; 240 payload and quality records; 48 assigned UMI audit rows passed')
if __name__=='__main__':run(sys.argv[1])
