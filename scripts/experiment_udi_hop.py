"""Toy hypothesis test: equal sample priors, off-diagonal hopping versus a listed UDI.
Not a Pheniqs implementation. Fixed parameters for a falsifiable positive/negative check.
"""
import math


def end_likelihood(observed, expected, qualities):
    if len(observed) != len(expected) or len(qualities) != len(expected):
        raise ValueError("incompatible lengths")
    return math.prod((1 - 10**(-q/10)) if a == b else 10**(-q/10)/3
                     for a,b,q in zip(observed, expected, qualities))


def classify(panel, ends, hop_prior):
    n = len(panel)
    if n < 2 or not 0 <= hop_prior < 1: raise ValueError("invalid prior or panel")
    a,b = [[end_likelihood(seq, row[i], qs) for row in panel]
           for i,(seq,qs) in enumerate(ends)]
    listed = [(1-hop_prior)*x*y/n for x,y in zip(a,b)]
    # Sum all distinct-source pairs in linear time, not an n-by-n matrix.
    sum_b = sum(b)
    hopped = hop_prior*sum(x*(sum_b-y) for x,y in zip(a,b))/(n*(n-1))
    k=max(range(n),key=listed.__getitem__); total=sum(listed)+hopped
    return k if total and listed[k]/total >= .99 else None


if __name__ == '__main__':
    panel=[('AAAA','CCCC'),('AAAT','GGGG')]
    # The last two records deliberately have indistinguishable observations but different origins.
    cases=[('exact',0,'AAAA','CCCC',40),('exact',1,'AAAT','GGGG',40),
           ('known-error',0,'AAAT','CCCC',10),('hopped',None,'AAAT','CCCC',10)]
    for prior in (0,.05):
        got=[classify(panel,[(a,[40,40,40,q]),(b,[40]*4)],prior) for _,_,a,b,q in cases]
        assert got == ([0,1,0,0] if prior==0 else [0,1,None,None]), got
        print(dict(prior=prior,known_correct=sum(g==row[1] for g,row in zip(got,cases) if row[1] is not None),unknown_accepted=int(got[-1] is not None)))
