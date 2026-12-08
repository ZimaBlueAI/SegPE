"""Replay the dual-index challenge with simulated independent two-SNP R1 evidence."""
import argparse
import gzip
import json
import random
import shutil
from collections import Counter
from pathlib import Path

import bench_matched as bench
from bench_recall_matched import trial


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    for arg in ("source","binary","pheniqs","output"):
        parser.add_argument(arg,type=Path)
    parser.add_argument("--seed",type=int,default=37289)
    args=parser.parse_args()
    source,binary,pheniqs,root=(p.resolve() for p in (args.source,args.binary,args.pheniqs,args.output))
    root.mkdir()
    left,middle,right="ACGTGCTA","TGAACC","GTACCTAG"
    bases="ACGT"
    parent=json.loads((source/"manifest.json").read_text())
    samples=parent["samples"]
    # Fixed genotypes, including heterozygotes and individuals sharing markers.
    gen_rng=random.Random(args.seed)
    genotypes=[[gen_rng.choice("ACGTMRY") for _ in range(2)] for _ in samples]
    codes={"M":"AC","R":"AG","Y":"CT",**{b:b for b in bases}}
    # Unknown donors are drawn independently from the same genotype distribution.
    outsiders=[[gen_rng.choice("ACGTMRY") for _ in range(2)] for _ in range(48)]
    refs=[line.split("\t")[5] for line in (source/"samples.tsv").read_text().splitlines()]
    with gzip.open(source/"I2.fq.gz","rb") as stream:
        i2=[s.strip().decode() for _,s,_,_ in zip(*[stream]*4,strict=True)]
    fp=root/"panel.tsv"
    fp.write_text(f"r1-two-snp-v1\t8\t{left}\t{middle}\t{right}\n"+
                  "".join(f"{s}\t{a}\t{b}\n" for s,(a,b) in zip(samples,genotypes)))
    summary={}
    bench.dump(root/"protocol.json",{"genotype_seed":args.seed,"source":str(source),
               "source_hashes":parent["fixture_sha256"],"binary_sha256":bench.digest(binary),
               "pheniqs_sha256":bench.digest(pheniqs),"snps_min_q":30,"orientation":"R1 forward"})
    for scenario,coverage,error in (("no-marker",0,0.001),("partial",0.4,0.001),("correlated-error",0.4,0.02)):
        data=root/scenario
        data.mkdir()
        for f in ("inputs.tsv","samples.tsv","I1.fq.gz","I2.fq.gz"):
            shutil.copy2(source/f,data/f)
        truth=bytearray((source/"truth.bin").read_bytes())
        rng=random.Random(713025+args.seed-37289)
        marker_reads=0
        with gzip.open(data/"R1.fastq.gz","wt") as out:
            for i in range(parent["records_or_pairs"]):
                off=152*i
                label=truth[off]
                seq=truth[off+2:off+77].decode()
                qual=truth[off+77:off+152].decode()
                covered=rng.random()<coverage
                donor=outsiders[rng.randrange(len(outsiders))] if label==255 else genotypes[label]
                alleles=[rng.choice(codes[v]) for v in donor]
                # Simulate a shared technical fault affecting both SNP positions
                # even though the basecaller reports high qualities.
                if rng.random()<error:
                    alleles=[rng.choice(bases.replace(v,"")) for v in alleles]
                if covered:
                    marker_reads+=1
                    insert=left+alleles[0]+middle+alleles[1]+right
                    end=8+len(insert)
                    seq=seq[:8]+insert+seq[end:]
                    qual=qual[:8]+"I"*len(insert)+qual[end:]
                truth[off+2:off+152]=(seq+qual).encode()
                out.write(f"@r{i}\n{seq}\n+\n{qual}\n")
        fixture=data,parent,refs,truth
        summary[scenario]={"marker_reads":marker_reads}
        for name,tool,setting in (
            ("segpe","segpe",["--errors","1","--udi-max-mismatch-q","10"]),
            ("segpe-fingerprint","segpe",["--errors","1","--udi-max-mismatch-q","10","--r1-fingerprint",str(fp)]),
            ("segpe-confirm","segpe",["--errors","2","--udi-max-mismatch-q","10","--r1-fingerprint",str(fp),"--confirm-double-rescue"]),
            ("pamld-permissive","pheniqs-pamld",(0.2,0.999999)),
            ("pamld","pheniqs-pamld",(0.2,0.9999999))):
            row=trial(data/name,fixture,tool,setting,str(binary if tool=="segpe" else pheniqs),4)
            summary[scenario][name]=row["accuracy"]
        # Score an equivalent post-filter on PAMLD using its own accepted calls.
        # Never supply the true origin to the exclusion rule.
        counts=Counter()
        decisions={}
        confirmations={}
        for path in (data/"pamld").glob("*.fastq"):
            candidate=samples.index(path.stem) if path.stem in samples else None
            for idx,_,header,seq,qual in bench.records(path):
                label=truth[152*idx]
                rejected=candidate is None or header[0].split(b":")[1]==b"Y"
                if not rejected and (seq[:8].decode()!=refs[candidate] or
                                      i2[idx]!=parent["second_indexes"][candidate]):
                    start=8+len(left)
                    second=start+1+len(middle)
                    text=seq.decode()
                    if (text[8:start]==left and text[start+1:second]==middle and
                        text[second+1:second+1+len(right)]==right and
                        all(qual[pos]>=63 and text[pos] in bases and text[pos] not in codes[gt]
                            for pos,gt in zip((start,second),genotypes[candidate]))):
                        rejected=True
                category=("unknown_rejected" if rejected else "unknown_accepted") if label==255 else (
                    "known_rejected" if rejected else "known_correct" if label==candidate else "known_wrong_sample")
                counts[category]+=1
                decisions[idx]=None if rejected else candidate
        assert sum(counts.values())==parent["records_or_pairs"]
        summary[scenario]["pamld-same-filter"]=dict(totals=counts)
        for path in (data/"pamld-permissive").glob("*.fastq"):
            if path.stem not in samples:
                continue
            candidate=samples.index(path.stem)
            for idx,_,header,seq,qual in bench.records(path):
                if decisions[idx] is not None or header[0].split(b":")[1]==b"Y":
                    continue
                text=seq.decode()
                if text[:8]==refs[candidate] or i2[idx]==parent["second_indexes"][candidate]:
                    continue
                first=8+len(left)
                second=first+1+len(middle)
                if (text[8:first]==left and text[first+1:second]==middle and
                    text[second+1:second+1+len(right)]==right and all(
                        qual[pos]>=63 and text[pos] in codes[gt]
                        for pos,gt in zip((first,second),genotypes[candidate]))):
                    confirmations[idx]=candidate
        revised=counts.copy()
        for idx,candidate in confirmations.items():
            label=truth[152*idx]
            revised["unknown_rejected" if label==255 else "known_rejected"]-=1
            revised["unknown_accepted" if label==255 else "known_correct" if label==candidate else "known_wrong_sample"]+=1
        summary[scenario]["pamld-confirm-postprocess"]=dict(totals=revised)
    bench.dump(root/"summary.json",summary)


if __name__=="__main__":
    main()
