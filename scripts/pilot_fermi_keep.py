"""FERMI run SRR8656149: paired prefix sample, not a redundant-UMI assay."""
import collections,csv,gzip,urllib.request,subprocess,json,os,sys
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
P=Path; N=5000; acc=os.environ.get('FERMI_RUN','SRR8656149'); row=next(r for r in csv.DictReader(open('runs.tsv'),delimiter='\t') if r['run_accession']==acc)
def download(item):
 e,url=item
 with urllib.request.urlopen('https://'+url,timeout=30) as response,gzip.GzipFile(fileobj=response) as gz,open(f'r{e}.fq','wb') as out:
  for _ in range(4*N):
   line=gz.readline();assert line;out.write(line)
if '--reuse-input' not in sys.argv:
 with ThreadPoolExecutor(2) as pool:list(pool.map(download,enumerate(row['fastq_ftp'].split(';'),1)))
def fq(p):
 with open(p) as f:
  for h in f:s=next(f).strip();next(f);q=next(f).strip();assert h.startswith('@') and len(s)==len(q);yield h.split()[0][1:].removesuffix('/1').removesuffix('/2'),s,q
reads=[list(fq(f'r{e}.fq')) for e in (1,2)];assert len(reads[0])==len(reads[1])==N and [k for k,*_ in reads[0]]==[k for k,*_ in reads[1]];assert len(set(k for k,*_ in reads[0]))==N
# Independent keep-only witnesses: after masking the 12 bp prefix, every remaining
# base aligns exactly, end to end, with high mapping quality to human reference.
ref=P.home()/'DNA-ABA/parabricks_sample/Ref/Homo_sapiens_assembly38.fasta'; keep=[]
for e,data in enumerate(reads,1):
 with open(f'mask{e}.fq','w') as out:
  for k,s,q in data:out.write(f'@{k}\n{s[12:]}\n+\n{q[12:]}\n')
 with open(f'ref{e}.sam','w') as out:subprocess.run(['bwa','mem','-t','1',ref,f'mask{e}.fq'],stdout=out,check=True)
 lengths={k:len(s)-12 for k,s,q in data};keep.append(set())
 for l in open(f'ref{e}.sam'):
  if l.startswith('@'):continue
  a=l.rstrip().split('\t');k=a[0]
  if int(a[1])&2308==0 and int(a[4])>=30 and a[5]==str(lengths[k])+'M' and 'NM:i:0' in a[11:]:keep[-1].add(k)
A='AGATCGGAAGAGC';P('a.fa').write_text('>common_illumina_prefix\n'+A+'\n');P('empty.fa').touch();P('segpe').mkdir(exist_ok=False);tools=P('../segpe-followup-20261127/tools').resolve();env=dict(os.environ,PYTHONPATH=str(tools/'python'),LD_LIBRARY_PATH=str(tools/'sys/usr/lib/aarch64-linux-gnu'));cmds={'segpe':['../asym-guard-i9DCigwl/baseline','--five-art-fa','empty.fa','--five-idx-fa','empty.fa','--three-art-fa','a.fa','--pe1-fastq','r1.fq','--pe2-fastq','r2.fq','--length-offset','0','--device','cpu','-n','1','-o','segpe'],'cutadapt':['/usr/bin/python3','-m','cutadapt','-j','1','-a',A,'-A',A,'-o','cut1.fq','-p','cut2.fq','r1.fq','r2.fq'],'fastp':[str(tools/'fastp-src/fastp'),'-i','r1.fq','-I','r2.fq','-o','fp1.fq','-O','fp2.fq','--adapter_sequence',A,'--adapter_sequence_r2',A,'-Q','-L','-G','-w','1']};paths={'segpe':['segpe/r1_unclassified.fastq','segpe/r2_unclassified.fastq'],'cutadapt':['cut1.fq','cut2.fq'],'fastp':['fp1.fq','fp2.fq']};stats={'reference_supported':[len(x) for x in keep],'same_first12':sum(a[1][:12]==b[1][:12] for a,b in zip(*reads))};P('commands.json').write_text(json.dumps(cmds,indent=2))
if '--end-profile' in sys.argv:
 # Frozen on SRR8656149; SegPE takes a shared panel, not end-specific constraints.
 r1prefix='GCGAATTTCGAC';P('a.fa').write_text('>r1_observed\n'+r1prefix+'\n>r2_common\n'+A+'\n');cmds['cutadapt'][cmds['cutadapt'].index('-a')+1]=r1prefix;cmds['fastp'][cmds['fastp'].index('--adapter_sequence')+1]=r1prefix
P('commands.json').write_text(json.dumps(cmds,indent=2))
if '--end-profile' in sys.argv:
 # Frozen on SRR8656149; SegPE takes a shared panel, not end-specific constraints.
 r1prefix='GCGAATTTCGAC';P('a.fa').write_text('>r1_observed\n'+r1prefix+'\n>r2_common\n'+A+'\n');cmds['cutadapt'][cmds['cutadapt'].index('-a')+1]=r1prefix;cmds['fastp'][cmds['fastp'].index('--adapter_sequence')+1]=r1prefix
P('commands.json').write_text(json.dumps(cmds,indent=2))
for tag,cmd in cmds.items():
 with open(tag+'.log','w') as log:subprocess.run(cmd,env=env,check=True,stdout=log,stderr=log)
 stats[tag]=[]
 for e,path in enumerate(paths[tag]):
  records=list(fq(path));obs={k:(s,q) for k,s,q in records};assert len(records)==len(obs),path;missing={k for k,s,q in reads[e]}-set(obs);assert len(obs)+len(missing)==N;changed=set()
  for k,s,q in reads[e]:
   if k in missing:continue
   x,v=obs[k];assert s.startswith(x) and v==q[:len(x)];
   if x!=s:changed.add(k)
  stats[tag].append({'missing':len(missing),'missing_reference_supported':len(missing&keep[e]),'trimmed':len(changed),'trimmed_reference_supported':len(changed&keep[e])})
print(json.dumps(stats));P('result.json').write_text(json.dumps(stats,indent=2))
