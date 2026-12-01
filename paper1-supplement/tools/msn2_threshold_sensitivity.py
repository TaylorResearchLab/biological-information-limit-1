#!/usr/bin/env python3
"""From pinned fluorescence: all-pair accuracy summaries and threshold-refit bootstrap."""
import argparse, hashlib, json
from itertools import combinations, product
from pathlib import Path
from zipfile import ZipFile
import numpy as np

SOURCE='a9be1b297d4945aae3b4d0c3d1734ac8ec4788da2e4bed8d43cd380e4783fd2b'
FOCAL=('DM_70min_175nM','FM7_786minINT_690nM')
CONTROL='info_theory_untreated'
SCHEMES={'max_median':(0,.5),'max_q25':(0,.25),'max_q75':(0,.75),
         'max_control95':(0,.95),'at120_median':(1,.5)}

def acc(p,q): return .5+.25*np.abs(p-q).sum()
def mi(p,q):
    def h(x):
        x=x[x>0]
        return -np.sum(x*np.log2(x))
    return h((p+q)/2)-(h(p)+h(q))/2

def marg(p):return np.array((p[2]+p[3],p[1]+p[3]))
def row(m,z):
    a,b=m
    return np.array([1-a-b+z,b-z,a-z,z])
def corners(m):return (max(0,sum(m)-1),min(m))
def width(p,q):
    a,b=marg(p),marg(q)
    upper=max(acc(row(a,u),row(b,v)) for u,v in product(corners(a),corners(b)))
    return upper-(.5+.5*np.max(np.abs(a-b)))
def read(z,s):
    out={}
    pre=f'source_data/{s}_SIP18_HXK1_'
    for f in z.namelist():
        if f.startswith(pre) and f.endswith('.txt'):
            a=np.loadtxt(z.open(f),delimiter=',').reshape(-1,2,64)
            w=np.lib.stride_tricks.sliding_window_view(a,11,axis=2)
            out[f[len(pre):-4]]=(w.mean(axis=-1).max(axis=-1),a[:,:,45:56].mean(axis=-1))
    assert len(out)==17
    return dict(sorted(out.items()))

def cut(x,w,orders,q):
    return np.array([x[o[np.searchsorted(np.cumsum(w[o]),q*w.sum())],j] for j,o in enumerate(orders)])
def order(x):return [np.argsort(x[:,j],kind='stable') for j in range(2)]
def probs(x,t,w=None):
    return (np.bincount(2*(x[:,0]>t[0])+(x[:,1]>t[1]),weights=w,minlength=4)
            / (len(x) if w is None else w.sum()))

def summarize(d):
    result={}
    for k,(f,q) in SCHEMES.items():
        groups=[d[CONTROL][f]] if k=='max_control95' else [v[f] for v in d.values()]
        x=np.concatenate(groups)
        t=cut(x,np.repeat([1/len(x) for x in groups],[len(x) for x in groups]),order(x),q)
        ps={k:probs(v[f],t) for k,v in d.items()}
        widths=[width(p,q) for p,q in combinations(ps.values(),2)]
        errors=[acc(row(marg(p),np.prod(marg(p))),row(marg(q),np.prod(marg(q))))-acc(p,q)
                for p,q in combinations(ps.values(),2)]
        result[k]={'width_pp_q0_25_50_75_100':(100*np.quantile(widths,[0,.25,.5,.75,1])).tolist(),
                   'max_abs_independence_error_pp':100*max(map(abs,errors)),
                   'over_accuracies':int(sum(e>1e-12 for e in errors)),
                   'focal_paired_bits':mi(*(ps[k] for k in FOCAL))}
    return result

def bootstrap(d,n,seed):
    ks=list(d)
    groups=[d[k][0] for k in ks]
    sizes=list(map(len,groups))
    x=np.concatenate(groups)
    orders=order(x)
    base=np.repeat([1/s for s in sizes],sizes)
    t0=cut(x,base,orders,.5)
    rng=np.random.default_rng(seed)
    result={k:[] for k in ['fixed_paired_bits','refit_paired_bits','fixed_width_pp','refit_width_pp']}
    for _ in range(n):
        w=[np.bincount(rng.integers(s,size=s),minlength=s) for s in sizes]
        t=cut(x,np.concatenate(w)*base,orders,.5)
        for mode,u in [('fixed',t0),('refit',t)]:
            p,q=(probs(d[k][0],u,w[ks.index(k)]) for k in FOCAL)
            result[mode+'_paired_bits'].append(mi(p,q))
            result[mode+'_width_pp'].append(100*width(p,q))
    return {k:np.quantile(v,[.025,.5,.975]).tolist() for k,v in result.items()}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive',type=Path)
    p.add_argument('--resamples',type=int,default=2000)
    p.add_argument('--seed',type=int,default=20261201)
    a=p.parse_args()
    assert hashlib.sha256(a.archive.read_bytes()).hexdigest()==SOURCE
    with ZipFile(a.archive) as z: data={s:read(z,s) for s in ('1x','2x')}
    assert sum(len(v[0]) for d in data.values() for v in d.values())==40458
    summaries={s:summarize(d) for s,d in data.items()}
    assert abs(summaries['1x']['max_median']['focal_paired_bits']-.013934)<1e-6
    assert [summaries[s]['max_median']['over_accuracies'] for s in data]==[99,112]
    print(json.dumps({'seed':a.seed,'draws':a.resamples,'summaries':summaries,
                      'bootstrap':bootstrap(data['1x'],a.resamples,a.seed)},indent=2))
if __name__=='__main__':main()
