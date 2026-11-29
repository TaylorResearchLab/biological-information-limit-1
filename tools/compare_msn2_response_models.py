"""Compare fixed-marginal models for the one-copy Msn2 reporter data.

Source: Hansen and O'Shea (2015), https://doi.org/10.7554/eLife.06559.
Download the eLife supplement and extract its nested source-data archive:
  curl -fL https://cdn.elifesciences.org/articles/06559/elife-06559-supp-v1.zip -o supplement.zip
  unzip -p supplement.zip elife_poa_e06559_Supplementary_File_1.zip > data.zip
  python tools/compare_msn2_response_models.py data.zip

Requires NumPy and SciPy. The scores use recorded cells and empirical marginals,
not independent replication. The untreated condition contributes to the fixed
reporter thresholds but is excluded from model fitting and scoring.
"""
import hashlib
import sys
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.optimize import brentq, minimize_scalar
from scipy.special import entr

if len(sys.argv) != 2:
    sys.exit("Usage: python tools/compare_msn2_response_models.py DATA_ZIP")

source=Path(sys.argv[1])
assert hashlib.sha256(source.read_bytes()).hexdigest()=='a9be1b297d4945aae3b4d0c3d1734ac8ec4788da2e4bed8d43cd380e4783fd2b'
with ZipFile(source) as z:
 d={}
 for n in z.namelist():
  if not n.startswith('source_data/1x_SIP18_HXK1_'):continue
  arr=np.loadtxt(z.open(n),delimiter=',')
  assert arr.shape[1]==128
  val=np.lib.stride_tricks.sliding_window_view(arr.reshape(-1,2,64),11,axis=2).mean(-1)
  d[n.split('1x_SIP18_HXK1_')[1][:-4]]=np.nanmax(val,axis=2)
 assert len(d)==17
def endpoints(a,b):return max(0,a+b-1),min(a,b)
keys=list(d)
def weighted_cut(j):
 xx=np.concatenate([d[k][:,j] for k in keys])
 ww=np.concatenate([np.full(len(d[k]),1/len(d[k])) for k in keys])
 idx=np.argsort(xx)
 return xx[idx[np.argmax(np.cumsum(ww[idx])>=len(keys)/2)]]
cut=np.array([weighted_cut(j) for j in range(2)])
print('Thresholds (SIP18, HXK1):',cut)
obs={k:np.bincount((d[k][:,0]>cut[0])*2+(d[k][:,1]>cut[1]),minlength=4)/len(d[k]) for k in keys}
def marg(p):return p[2]+p[3],p[1]+p[3]
def channel(a,b,q):return np.array([1-a-b+q,b-q,a-q,q]).clip(0,1)
def mi(x,y):return sum(entr((x+y)/2)-(entr(x)+entr(y))/2)/np.log(2)
def endpoints(a,b):return max(0,a+b-1),min(a,b)
keys=[k for k in obs if not k.startswith('info_')]
def linked(k,theta):
 a,b=marg(obs[k]); l,h=endpoints(a,b)
 if h-l<1e-13: return channel(a,b,l)
 z=np.exp(theta)
 def fn(q):
  p=channel(a,b,q)
  return p[0]*p[3]-z*p[1]*p[2]
 return channel(a,b,brentq(fn,l,h,xtol=1e-14))
def loss(k,theta):
 q=linked(k,theta);p=obs[k]; ok=p>0
 return -sum(p[ok]*np.log2(q[ok]))
def fit(train):
 return minimize_scalar(lambda t: np.mean([loss(k,t) for k in train]),bounds=(-8,8),method='bounded').x
rows=[]
for test in keys:
 train=[k for k in keys if k!=test]; same=[k for k in train if k[:2]==test[:2]]
 t=fit(train); u=fit(same)
 rows.append([loss(test,a) for a in (0,t,u)])
 print(test, *[round(v,6) for v in rows[-1]],round(np.exp(t),4),round(np.exp(u),4))
a=np.array(rows)
print('condition-macro losses',a.mean(0))
print('win vs independent',((a[:,1:] - a[:,:1])< -1e-8).sum(0))
print('protocol type improvement vs shared',np.mean(a[:,1]-a[:,2]),sum(a[:,2]<a[:,1]-1e-8))

sustained="DM_70min_175nM"
pulsed="FM7_786minINT_690nM"
train=[k for k in keys if k not in {sustained,pulsed}]
theta=fit(train)
print("Headline contrast information (bits; both joint distributions withheld)")
print("independent",mi(linked(sustained,0),linked(pulsed,0)))
print("shared",mi(linked(sustained,theta),linked(pulsed,theta)))
print("observed",mi(obs[sustained],obs[pulsed]))
print("sustained 175 nM P(11), independent/shared/observed",
      linked(sustained,0)[3],linked(sustained,fit([k for k in keys if k!=sustained]))[3],obs[sustained][3])
