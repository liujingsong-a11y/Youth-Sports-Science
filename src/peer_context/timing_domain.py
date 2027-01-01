"""Matched-person domain contrast: school belonging vs life satisfaction.
Refit both standardized outcomes under each of 80 student replicate weights.
"""
import sys
import numpy as np,pandas as pd
from scipy.linalg import qr
import analyze as a
from timing_brr import load,raw_design
from timing_climate import OUT
def fit(g,mode,reps):
 need=['belong','life','before','after','total','male','ses','age','w']+reps
 if mode=='adjusted':need+=['immig','repeat','grade','work_b','work_a']
 z=g.dropna(subset=need).copy();z=z[(z.w>0)&(z.before<5)&(z.after<5)]
 z=z[z.groupby('cluster').cluster.transform('size')>=5]
 if len(z)<250:return
 z['fe']=pd.factorize(pd.MultiIndex.from_arrays([z.cluster,z.total]))[0];z=z[z.groupby('fe').after.transform('nunique')>=2].copy()
 if len(z)<250 or z.cluster.nunique()<20:return
 z=z.sort_values('fe',kind='stable');f=z.fe.to_numpy();starts=np.r_[0,np.flatnonzero(f[1:]!=f[:-1])+1];idx=np.cumsum(np.r_[0,(f[1:]!=f[:-1]).astype(int)])
 W=z[['w']+reps].to_numpy(float);Y=z[['belong','life']].to_numpy(float);X0=raw_design(z,'adjusted' if mode=='adjusted' else 'exact')
 if not np.isfinite(W).all() or (W<0).any():return
 def dm(A,w,den):
  sums=np.add.reduceat(A*w[:,None],starts,axis=0);return A-(sums/den[:,None])[idx]
 w0=W[:,0];den=np.add.reduceat(w0,starts);XX=dm(X0,w0,den);keep=XX.std(0)>1e-10
 if not keep[-2:].all():return
 X=XX[:,keep];T=X[:,-2:];C=X[:,:-2]
 if np.linalg.matrix_rank(T)<2:return
 Q,_=np.linalg.qr(T,mode='reduced');res=C-Q@(Q.T@C);_,rr,piv=qr(res,mode='economic',pivoting=True);rank=int((np.abs(np.diag(rr))>1e-9).sum());sel=np.r_[np.sort(piv[:rank]),np.arange(X.shape[1]-2,X.shape[1])].astype(int);X0=X0[:,keep][:,sel]
 def calc(j):
  w=W[:,j];den=np.add.reduceat(w,starts)
  if np.any(den<=0):return
  A=dm(X0,w,den);mu=np.average(Y,axis=0,weights=w);sd=np.sqrt(np.average((Y-mu)**2,axis=0,weights=w))
  if (sd<=0).any():return
  B=dm(Y,w,den)/sd
  try:b=np.linalg.solve(A.T@(A*w[:,None]),A.T@(B*w[:,None]))
  except np.linalg.LinAlgError:return
  return b[-2,:]
 b=calc(0)
 if b is None:return
 R=[]
 for j in range(1,81):
  q=calc(j)
  if q is None:return
  R.append(q)
 R=np.asarray(R);delta=R-b;V=delta.T@delta/20
 out=[]
 for name,c in [('belong',[1,0]),('life',[0,1]),('difference',[1,-1])]:
  c=np.asarray(c);out.append([name,len(z),z.cluster.nunique(),float(c@b),float(np.sqrt(max(0,c@V@c))),int((z.total<=1).sum())])
 return out
for db in sys.argv[1:]:
 d,reps=load(db);rows=[]
 for site,g in d.groupby('site',sort=True):
  for mode in ['exact','adjusted']:
   q=fit(g,mode,reps)
   if q is None:continue
   for term,n,G,b,se,nlow in q:rows.append([db,site,mode,'matched_outcomes','domain_brr',term,n,G,b,se,nlow])
  print(db,site,len(rows),flush=True)
 r=pd.DataFrame(rows,columns='db site mode outcome model term n clusters beta se nlow'.split());a.synth(r).to_csv(OUT/f'{db}_domain.csv',index=False);r.to_csv(OUT/f'{db}_domain_site.csv',index=False)
