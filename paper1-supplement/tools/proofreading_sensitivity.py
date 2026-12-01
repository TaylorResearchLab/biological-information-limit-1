#!/usr/bin/env python3
"""Input-weight and rate-mapping sensitivity in proofreading models."""
from math import log2
import json

# Zaher and Green 2010, Table 1 (UUC); tuples are observed rate, half-width,
# dissociation rate, half-width. Acceptance intervals are fixed sensitivity inputs.
DATA = {
    'WT': ((25, 1.8, .50, .007), (1.2, .12, 47, 2.1), (.048, .052)),
    'rpsD12': ((31, 1.5, .43, .002), (3.9, .25, 4, .1), (.046, .054)),
}

def h(p):
    return -sum(x*log2(x) for x in (p,1-p) if x>0)

def mi(c,n,p):
    return h((1-p)*c+p*n)-(1-p)*h(c)-p*h(n)

def gain(c,n,bc,bn,p):
    w=(1-p)*c+p*n
    return w*mi(bc,bn,p*n/w) if w else 0.

def corners(name,p,factor):
    # Independently scale each apparent forward rate by [1/factor,factor].
    def a(g,dg,k,dk,upper):
        g=(g+dg if upper else g-dg)*(factor if upper else 1/factor)
        k=k-dk if upper else k+dk
        return g/(g+k)
    c,n,bn=DATA[name]
    return [gain(a(*c,False),a(*n,False),.9,bn[1],p),
            gain(a(*c,True),a(*n,True),1.,bn[0],p)]

def gap(p,factor):
    return corners('rpsD12',p,factor)[0]-corners('WT',p,factor)[1]

def tipping(p):
    lo,hi=1.,64.
    assert gap(p,lo)>0>gap(p,hi)
    for _ in range(60):
        mid=(lo+hi)/2
        if gap(p,mid)>0:lo=mid
        else:hi=mid
    return hi

def main():
    rib={}
    for p in (.01,.1,.5):
        t=tipping(p)
        rib[str(p)]={'reference':{n:corners(n,p,1) for n in DATA},
                     'gap_at_factor_2':gap(p,2),'factor_at_first_overlap':t}
    tcr={}
    for p in (.5,.1,.01,.001):
        # Completed agonist vs self with prior p on agonist.
        vals=[mi((1/11)**d,(10/11)**d,p) for d in range(1,101)]
        d=max(range(1,101),key=lambda d:vals[d-1])
        tcr[str(p)]=[d,vals[d-1]]
    assert abs(rib['0.5']['reference']['WT'][0]-.029533)<1e-6
    assert abs(rib['0.5']['reference']['rpsD12'][1]-.615902)<1e-6
    print(json.dumps({'ribosome':rib,'tcr':tcr},indent=2))
if __name__=='__main__':main()
