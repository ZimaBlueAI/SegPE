"""Enumerated observations, not a frequency model or a production caller.
Permit only one substitution total, at a marked low-quality position.
"""
from collections import defaultdict,Counter
from itertools import product
import json

def evidence(x,q,words):return {i for i,w in enumerate(words) if x==w or (q is not None and x[:q]+x[q+1:]==w[:q]+w[q+1:])}

def run(panel):
    a,b=zip(*panel);obs=defaultdict(set)
    for i,j in product(range(len(a)),repeat=2):
        origin=i if i==j else -1
        for k,w in enumerate((a[i],b[j])):
            for pos in range(len(w)):
                for base in 'ACGT':
                    ends=[a[i],b[j]];ends[k]=w[:pos]+base+w[pos+1:];obs[(*ends,k,pos)].add(origin)
    tally=Counter()
    for (x,y,k,q),origins in obs.items():
        l=evidence(x,q if k==0 else None,a);r=evidence(y,q if k==1 else None,b);valid=l&r
        joint=next(iter(valid)) if len(valid)==1 else None
        guard=joint if len(l)*len(r)==len(valid) else None
        assert (guard is not None)==(len(origins)==1 and -1 not in origins)
        if guard is not None:assert origins=={guard}
        tally['observable_patterns']+=1;tally['listed_only_accepted']+=joint is not None;tally['listed_only_hop_compatible']+=joint is not None and -1 in origins;tally['guard_accepted']+=guard is not None
    return tally
if __name__=='__main__':print(json.dumps({name:run(p) for name,p in {'near':[('AAAA','CCCC'),('AAAT','CCCT'),('AATT','CCTT'),('TTTT','GGGG')],'separated':[('AAAA','CCCC'),('CCCC','TTTT'),('GGGG','AAAA'),('TTTT','GGGG')]}.items()},indent=2))
