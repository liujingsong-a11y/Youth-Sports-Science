"""python src/hbsc/replicate.py /path/to/Allrounds_CSV.zip"""
from check import load
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
rows=[]
for y in [2018,2022]:
 d=load(y);print(y,len(d),flush=True)
 for mode in ['any','weekly','age15','mvpa']:
  col='physact60' if mode=='mvpa' else 'timeexe'
  f=d.dropna(subset=['weight','countryno','cluster','sex','agecat','IRRELFAS_LMH','beenbullied','lifesat',col])
  if mode=='age15':f=f[f.agecat==3]
  for c,g in f.groupby('countryno'):
   a=(g.physact60>0 if mode=='mvpa' else g.timeexe<=(4+(y==2022) if mode=='weekly' else 6+(y==2022))).to_numpy(float)
   v=(g.beenbullied>=3).to_numpy(float);w=g.weight.to_numpy()
   if len(g)<500 or np.bincount((2*v+a).astype(int),minlength=4).min()<20:continue
   h=pd.factorize(g.cluster)[0];s=g.lifesat.to_numpy()
   X=np.column_stack([a,a*v,v,g.sex,g.agecat==2,g.agecat==3,g.IRRELFAS_LMH==2,g.IRRELFAS_LMH==3])
   Y=np.column_stack([s,s<=4,np.maximum(5-s,0),np.maximum(s-5,0)])
   def dm(z):return z-(np.bincount(h,weights=w*z)/np.bincount(h,weights=w))[h]
   X=np.stack([dm(j) for j in X.T],1);G=(X.T*w)@X;inv=np.linalg.pinv(G);assert np.isclose((inv@G)[1,1],1)
   b=inv@(X.T*w)@Y;assert np.allclose(b[:,0],b[:,3]-b[:,2])
   rows.append([y,c,mode,len(g),*b[1],b[0,1],b[0,1]+b[1,1]])
r=pd.DataFrame(rows,columns='year system mode n life low deficit high less frequent'.split());out=[]
for m,g in r.groupby('mode'):
 ids=set(g[g.year==2018].system)&set(g[g.year==2022].system)
 for y,f in g[g.system.isin(ids)].groupby('year'):
  for k in ['low','life','deficit','high']:
   x=f[k];b=x.mean();hw=t.ppf(.975,len(x)-1)*x.sem()
   out.append([m,y,k,len(x),f.n.sum(),b,b-hw,b+hw,2*t.sf(abs(b/x.sem()),len(x)-1),f.less.mean(),f.frequent.mean()])
q=pd.DataFrame(out,columns='model year outcome systems n mean lo hi p low_less low_frequent'.split())
p=q.p.sort_values();q.loc[p.index,'holm']=np.minimum(1,np.maximum.accumulate(p.values*np.arange(len(p),0,-1)))
q.to_csv(Path(__file__).resolve().parents[2]/'results/hbsc/replication.csv',index=False)
print(q[(q.model=='any')|(q.outcome=='low')].round(5).to_string(index=False))
