"""Offline FAR-matched experiment. Independent simulation seeds, not a production decoder."""
import random,math,json,time
from experiment_udi_hop import end_likelihood

PANEL=[(f'{a}{b}AC',f'{b}{a}GT') for a in 'ACGT' for b in 'ACGT']

def batch(seed,n):
    rng=random.Random(seed)
    for _ in range(n):
        i=rng.randrange(len(PANEL));mode=rng.choices(['known','hop','unknown'],[6,2,2])[0];j=i if mode!='hop' else (i+rng.randrange(1,len(PANEL)))%len(PANEL)
        seqs=(PANEL[i][0],PANEL[j][1]) if mode!='unknown' else tuple(''.join(rng.choices('ACGT',k=4)) for _ in (0,1));ends=[]
        for seq in seqs:
            qs=rng.choices([6,10,20,35],weights=[1,2,3,6],k=4);seq=''.join(rng.choice([c for c in 'ACGT' if c!=s]) if rng.random()<10**(-q/10) else s for s,q in zip(seq,qs));ends.append((seq,qs))
        yield ends,i if mode=='known' else None

def scores(ends):
    a,b=([end_likelihood(seq,row[k],qs) for row in PANEL] for k,(seq,qs) in enumerate(ends)); w=[x*y for x,y in zip(a,b)];n=len(w);i=max(range(n),key=w.__getitem__);background=4**-8; s=sum(w)/n; sb=sum(b); hop=sum(x*(sb-y) for x,y in zip(a,b))/(n*(n-1));return i,[w[i]/n/(s+0.2*background),w[i]/n/(s+0.2*background+0.2*hop)]

def run():
    result={};start=time.perf_counter();cal=[scores(x)[1] for x,i in batch(1101,6000) if i is None]; thresholds=[sorted(c[k] for c in cal)[int(.99*len(cal))] for k in (0,1)];test=[(i,*scores(x)) for x,i in batch(1102,12000)]
    for k,name in enumerate(['uniform_background','background_plus_hop']):
        neg=sum(i is None for i,_,_ in test);known=len(test)-neg;correct=sum(i==j and s[k]>thresholds[k] for i,j,s in test);wrong=sum(i is not None and i!=j and s[k]>thresholds[k] for i,j,s in test);fa=sum(i is None and s[k]>thresholds[k] for i,j,s in test);result[name]=dict(calibration_negatives=len(cal),threshold=thresholds[k],known=known,correct=correct,wrong_sample=wrong,negatives=neg,false_accept=fa,recall=correct/known,FAR=fa/neg)
    result['combined_experiment_seconds']=time.perf_counter()-start;return result
if __name__=='__main__':print(json.dumps(run(),indent=2))
