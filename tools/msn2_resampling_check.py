"""Conditional cell-resampling sensitivity at fixed published thresholds; not between-run inference."""
import argparse,hashlib,json
from pathlib import Path
from zipfile import ZipFile
import numpy as np
from scipy.special import entr, xlogy
from scipy.optimize import minimize

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive")
    p.add_argument("--resamples",type=int,default=2000)
    p.add_argument("--seed",type=int,default=20261129)
    args=p.parse_args()
    archive=Path(args.archive)
    assert hashlib.sha256(archive.read_bytes()).hexdigest()=="a9be1b297d4945aae3b4d0c3d1734ac8ec4788da2e4bed8d43cd380e4783fd2b"
    features={}
    with ZipFile(archive) as z:
        for name in z.namelist():
            prefix="source_data/1x_SIP18_HXK1_"
            if not name.startswith(prefix): continue
            arr=np.loadtxt(z.open(name),delimiter=",")
            windows=np.lib.stride_tricks.sliding_window_view(arr.reshape(-1,2,64),11,axis=2).mean(-1)
            features[name[len(prefix):-4]]=np.nanmax(windows,axis=2)
    assert len(features)==17
    xs=np.concatenate(list(features.values()))
    ws=np.concatenate([np.full(len(x),1/len(x)) for x in features.values()])
    def cutoff(j):
        order=np.argsort(xs[:,j])
        return xs[order[np.argmax(np.cumsum(ws[order])>=len(features)/2)],j]
    cut=np.array([cutoff(0),cutoff(1)])
    keys=sorted(k for k in features if not k.startswith("info_"))
    assert len(keys)==16
    counts=np.array([np.bincount((features[k][:,0]>cut[0])*2+(features[k][:,1]>cut[1]),minlength=4) for k in keys])
    sizes=counts.sum(axis=1)
    ps=counts/sizes[:,None]
    rng=np.random.default_rng(args.seed)
    ps=np.concatenate((ps[None],np.stack([rng.multinomial(n,p,size=args.resamples)/n for n,p in zip(sizes,ps)],axis=1)))
    ps=ps[:,None,:,:] # replicate × fit × condition × outcome
    a,b=ps[...,2]+ps[...,3],ps[...,1]+ps[...,3]
    def joint(theta):
        z=np.exp(theta)
        c=1+(z-1)*(a+b)
        disc=np.maximum(0,c*c-4*z*(z-1)*a*b)
        q=np.clip(2*z*a*b/np.maximum(c+np.sqrt(disc),1e-300),np.maximum(0,a+b-1),np.minimum(a,b))
        return np.stack([1-a-b+q,b-q,a-q,q],axis=-1).clip(0,1)
    def loss(theta):
        return -xlogy(ps,joint(theta).clip(1e-300,1)).sum(axis=-1)/np.log(2)
    mask=~np.eye(16,dtype=bool)
    ind=[keys.index("DM_70min_175nM"),keys.index("FM7_786minINT_690nM")]
    both=np.ones(16,dtype=bool); both[ind]=False
    masks=np.concatenate((mask,mask & np.equal.outer([k[:2] for k in keys],[k[:2] for k in keys]),both[None]))
    def objective(theta):
        return np.sum(loss(theta[...,None])*masks,axis=-1)
    l=np.full((len(ps),len(masks)),-8.); h=-l
    for _ in range(37):
        m1=(2*l+h)/3; m2=(l+2*h)/3
        left=objective(m1)<=objective(m2)
        l=np.where(left,l,m1); h=np.where(left,m2,h)
    theta=(l+h)/2
    j=np.arange(16)
    i0=loss(0)[:,0,:].mean(axis=-1)
    s=loss(theta[...,None])
    sh=s[:,j,j].mean(axis=-1); sc=s[:,16+j,j].mean(axis=-1)
    def mi(probs):
        return np.sum(entr(probs.mean(axis=-2))-entr(probs).mean(axis=-2),axis=-1)/np.log(2)
    di=mi(joint(0)[:,0,ind,:])
    ds=mi(joint(theta[:,-1,None,None])[:,0,ind,:])
    do=mi(ps[:,0,ind,:])
    # Sharp upper endpoints are corners by convexity in the channel.
    x,y=a[:,0,ind],b[:,0,ind]
    lo,hi=np.maximum(0,x+y-1),np.minimum(x,y)
    def make(x,y,t):
        return np.stack([1-x-y+t,y-t,x-t,t],axis=-1).clip(0,1)
    upper=np.max([mi(make(x,y,np.where(pattern,hi,lo))) for pattern in ((0,0),(0,1),(1,0),(1,1))],axis=0)
    lower=np.empty(len(x))
    for i in range(len(x)):
        u,v=x[i],y[i]
        def f(z):
            return mi(make(u,v,lo[i]+z*(hi[i]-lo[i])))
        marginal=max(mi(np.stack([u,1-u],axis=-1)),mi(np.stack([v,1-v],axis=-1)))
        # First check whether the less-informative reporter can be generated
        # from the other through a source-independent binary channel.
        for src,dst in ((u,v),(v,u)):
            if abs(src[1]-src[0]) < 1e-14: continue
            slope=(dst[1]-dst[0])/(src[1]-src[0])
            intercept=dst[0]-slope*src[0]
            if 0<=intercept<=1 and 0<=intercept+slope<=1:
                lower[i]=marginal
                break
        else:
            sol=minimize(f,[.5,.5],method="SLSQP",bounds=[(0.,1.)]*2,options={"ftol":1e-13,"maxiter":200})
            assert sol.success, sol.message
            lower[i]=max(marginal,sol.fun)
    assert round(lower[0],3)==.009 and round(upper[0],3)==.916
    assert np.all((lower<do+1e-8)&(upper>do-1e-8))
    stats={"loss_independent":i0,"loss_shared":sh,"loss_schedule":sc,"gain_shared_vs_independent":i0-sh,"gain_schedule_vs_shared":sh-sc,"information_independent":di,"information_shared":ds,"information_paired":do,"compatible_lower":lower,"compatible_upper":upper}
    assert np.allclose([i0[0],sh[0],sc[0],di[0],ds[0],do[0]],[1.2917925,1.27837473,1.27815737,.0103652,.0121216,.0139335],atol=2e-6,rtol=0)
    stats.update(paired_minus_independent=do-di, paired_minus_shared=do-ds, shared_minus_independent=ds-di)
    print(json.dumps({"replicates":args.resamples,"seed":args.seed,"values":{k:{"observed":v[0],"cell_resampling_percentiles":np.quantile(v[1:],[.025,.5,.975]).tolist()} for k,v in stats.items()}},indent=2))
if __name__=="__main__": main()
