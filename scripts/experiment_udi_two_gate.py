"""Independent enumerated hop likelihood and frozen two-gate synthetic benchmark."""
import json, math, random
import experiment_udi_heldout as sim
from experiment_udi_hop import end_likelihood


def evaluate(ends, verify=False):
    p=sim.PANEL;n=len(p);a,b=([end_likelihood(seq,row[k],qs) for row in p] for k,(seq,qs) in enumerate(ends));w=[x*y for x,y in zip(a,b)]; total=sum(w);sb=sum(b);h=sum(x*(sb-y) for x,y in zip(a,b))/(n*(n-1))
    if verify:
        oracle=math.fsum(x*y for i,x in enumerate(a) for j,y in enumerate(b) if i!=j)/(n*(n-1));assert math.isclose(oracle,h,rel_tol=1e-8,abs_tol=1e-24),(oracle,h)
    i=max(range(n),key=w.__getitem__);panel=total/n/(total/n+.2*4**-8+.2*h);return i,w[i]/n/(total/n+.2*4**-8),panel,w[i]/total


def rows(seed,n):return [(label,*evaluate(e,idx<256)) for idx,(e,label) in enumerate(sim.batch(seed,n))]

def count(data,rule):
    a=b=c=neg=known=0
    for truth,i,s,p,g in data:
        known+=truth is not None;neg+=truth is None
        if rule(s,p,g):
            a+=truth==i;b+=truth is not None and truth!=i;c+=truth is None
    return dict(correct=a,wrong=b,false_accept=c,known=known,negative=neg)

def panel(seed):
    rng=random.Random(seed); letters='ACGT';maps=[[''.join(rng.sample(letters,4)) for _ in range(4)] for _ in range(2)];return [tuple(''.join(maps[k][j][letters.index(c)] for j,c in enumerate(end)) for k,end in enumerate(row)) for row in original]

if __name__=='__main__':
    original=sim.PANEL;cal=rows(4201,16000);grid=(.5,.7,.85,.90,.95,.98,.99,.995,.998,.999,.9995,1.);rules=[];report={}
    for name in ('baseline','two_gate'):
        best=None
        for t in grid:
            for u in ((0.,) if name=='baseline' else grid):
                rule=lambda s,p,g,t=t,u=u: (s>t if name=='baseline' else p>t and g>u)
                v=count(cal,rule)
                if v['wrong']<=.0005*v['known'] and v['false_accept']<=.015*v['negative']:
                    key=(v['correct'],-v['wrong'],-v['false_accept']);
                    if best is None or key>best[0]:best=(key,t,u,v)
        _,t,u,v=best;report[name]=dict(threshold=[t,u],calibration=v,test=[]);rules.append(lambda s,p,g,t=t,u=u,name=name:s>t if name=='baseline' else p>t and g>u)
    for seed in (711,712,713):
        sim.PANEL=panel(seed);data=rows(seed,12000)
        for (name,info),rule in zip(report.items(),rules):info['test'].append(count(data,rule))
    print(json.dumps(report,indent=2))
