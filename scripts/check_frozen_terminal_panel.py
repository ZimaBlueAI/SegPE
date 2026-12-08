import collections,json,pathlib,random,subprocess,sys
rng=random.Random(340819);A='AGATCGGAAGAGCTAGGCTA';P=pathlib.Path;P('empty.fa').touch();P('adapter.fa').write_text('>a\n'+A+'\n');truth={}
with open('r1.fq','w') as f,open('r2.fq','w') as g:
 for i in range(3600):
  mode=('true_exact','true_sub','native_exact','native_sub')[i%4];n=(6,7,8)[i//4%3];tail=A[:n];
  if mode.endswith('sub'):j=rng.randrange(n);tail=tail[:j]+rng.choice([c for c in 'ACGT' if c!=tail[j]])+tail[j+1:]
  x=''.join(rng.choices('ACGT',k=64));mate=''.join(rng.choices('ACGT',k=80));raw=x+tail;payload=x if mode.startswith('true') else raw;qual=''.join(chr(33+rng.randrange(18,41)) for _ in raw);truth[f't{i}/1']=(mode,n,payload,qual[:len(payload)]);f.write(f'@t{i}/1\n{raw}\n+\n{qual}\n');g.write(f'@t{i}/2\n{mate}\n+\n'+('I'*80)+'\n')
for tag,binary in zip(('base','guard'),sys.argv[1:]):
 P(tag).mkdir();subprocess.run([binary,'--five-art-fa','empty.fa','--five-idx-fa','empty.fa','--three-art-fa','adapter.fa','--pe1-fastq','r1.fq','--pe2-fastq','r2.fq','--length-offset','0','-n','1','-o',tag],check=True);c=collections.defaultdict(collections.Counter);seen=set()
 with (P(tag)/'r1_unclassified.fastq').open() as r:
  for h in r:
   k=h.strip()[1:];assert k not in seen;seen.add(k);s=next(r).strip();next(r);q=next(r).strip();mode,n,pay,qual=truth[k];c[mode]['exact' if (s,q)==(pay,qual) else 'over' if len(s)<len(pay) else 'under' if len(s)>len(pay) else 'other']+=1
 assert seen==truth.keys();print(tag,json.dumps(c))
