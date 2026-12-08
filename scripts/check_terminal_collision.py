"""Same PE observations, distinct terminal-adapter origins. Run in a fresh directory."""
from pathlib import Path
import json,subprocess,sys
A='AGATCGGAAGAGCTAGGCTA'
# R2 suffix AGATCGA: six native bases + A, or a seven-base tail with one substitution.
R2='CATGTAAAGCTATCCTATCAAGGGTAAATACCGCTGTAATCTAGTAACGACACTGCCTAGATCGA'
def main(binary,source):
 lines=Path(source).read_text().splitlines();i=next(i for i,line in enumerate(lines) if line.startswith('@unrelated_tail_149/1'));r1=lines[i+1]
 Path('empty.fa').touch();Path('adapter.fa').write_text('>a\n'+A+'\n');Path('out').mkdir()
 for end,s in enumerate([r1,R2],1):Path(f'R{end}.fq').write_text(''.join(f'@{k}/{end}\n{s}\n+\n'+('I'*len(s))+'\n' for k in ('short','long','native')))
 subprocess.run([binary,'--five-art-fa','empty.fa','--five-idx-fa','empty.fa','--three-art-fa','adapter.fa','--pe1-fastq','R1.fq','--pe2-fastq','R2.fq','--length-offset','0','-n','1','-o','out'],check=True)
 out=Path('out/R2_unclassified.fastq').read_text().splitlines();got={out[i][1:].split('/')[0]:len(out[i+1]) for i in range(0,len(out),4)};truth={'short':64,'long':58,'native':65};assert got.keys()==truth.keys();print(json.dumps({k:[v,got[k],got[k]-v] for k,v in truth.items()}))
if __name__=='__main__':main(*sys.argv[1:])
