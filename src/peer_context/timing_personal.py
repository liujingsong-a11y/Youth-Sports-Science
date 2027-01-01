"""Individual social adversity moderation, strict same-school/uncensored-frequency FE.
Exploratory; no causal buffering inference.
"""
import sys
import numpy as np,pandas as pd
from scipy.linalg import qr
import analyze as a
from timing_brr import load
from timing_climate import OUT
KEYS=['bully','safe','fam']
def fit(g,y,mode,reps,brr):
 need=[y,'before','after','total','male','ses','age','w']+KEYS+reps
 if mode=='adjusted':need+=['immig','repeat','grade','work_b','work_a']
 z=g.dropna(subset=need).copy();z=z[(z.w>0)&(z.before<5)&(z.after<5)]
 z=z[z.groupby('cluster').cluster.transform('size')>=5]
 if len(z)<250:return
 z['fe']=pd.factorize(pd.MultiIndex.from_arrays([z.cluster,z.total]))[0];z=z[z.groupby('fe').after.transform('nunique')>=2].copy()
 if len(z)<250 or z.cluster.nunique()<20:return
 z=z.sort_values('fe',kind='stable');f=z.fe.to_numpy();starts=np.r_[0,np.flatnonzero(f[1:]!=f[:-1])+1];idx=np.cumsum(np.r_[0,(f[1:]!=f[:-1]).astype(int)])
 W=z[['w']+reps].to_numpy(float);yy=z[y].to_numpy(float);m=z.male.to_numpy(float)-.5;s=z.ses.to_numpy(float);age=z.age.to_numpy(float);aft=z.after.to_numpy(float);v=z[KEYS].to_numpy(float)
 cat=pd.get_dummies(z.total.astype(int),drop_first=True,dtype=float).to_numpy()
 ctrl=np.column_stack([cat*m[:,None],cat*s[:,None],m,s,age,age*m,s*m,aft*m,aft*s,aft,v,*[cat*v[:,i,None] for i in range(3)]])
 if mode=='adjusted':ctrl=np.column_stack([ctrl,pd.get_dummies(z[['immig','repeat','grade','work_b','work_a']].astype(int).astype(str),drop_first=True,dtype=float).to_numpy()])
 X0=np.column_stack([ctrl,aft[:,None]*v])
 def dm(A,w,den):
  sums=np.add.reduceat(A*w[:,None],starts,axis=0);return A-(sums/den[:,None])[idx]
 w0=W[:,0];den=np.add.reduceat(w0,starts);XX=dm(X0,w0,den);keep=XX.std(0)>1e-10
 if not keep[-3:].all():return
 X=XX[:,keep];target=X[:,-3:];C=X[:,:-3]
 if np.linalg.matrix_rank(target)<3:return
 Q,_=np.linalg.qr(target,mode='reduced');res=C-Q@(Q.T@C)
 _,rr,piv=qr(res,mode='economic',pivoting=True);rank=int((np.abs(np.diag(rr))>1e-9).sum());sel=np.r_[np.sort(piv[:rank]),np.arange(X.shape[1]-3,X.shape[1])].astype(int);X0=X0[:,keep][:,sel]
 scl=y in ['belong','life'];n=len(z);cl=z.cluster.astype(str).to_numpy()
 if not np.isfinite(W).all() or (W<0).any():return
 def calc(j):
  w=W[:,j];den=np.add.reduceat(w,starts)
  if np.any(den<=0):return
  A=dm(X0,w,den);B=yy-(np.add.reduceat(yy*w,starts)/den)[idx]
  if scl:
   mu=np.average(yy,weights=w);sd=np.sqrt(np.average((yy-mu)**2,weights=w))
   if sd<=0:return
   B=B/sd
  try:b=np.linalg.solve(A.T@(A*w[:,None]),A.T@(B*w))
  except np.linalg.LinAlgError:return
  return b,A,B
 out=calc(0)
 if out is None:return
 b,A,B=out;r=a.fit(B,A,w0/w0.mean(),cl)
 if r is None:return
 _,V,G=r;df=n-A.shape[1]-len(starts)
 if df<=0:return
 V*= (n-A.shape[1])/df
 vb=None
 if brr:
  R=[]
  for j in range(1,81):
   q=calc(j)
   if q is None:return
   R.append(q[0][-3:])
  delta=np.asarray(R)-b[-3:];vb=delta.T@delta/20
 return [(k,n,G,float(b[-3+i]),float(np.sqrt(max(0,V[-3+i,-3+i]))),float(np.sqrt(max(0,vb[i,i]))) if vb is not None else np.nan,int((z.total<=1).sum())) for i,k in enumerate(KEYS)]
for db in sys.argv[1:]:
 d,reps=load(db);rows=[]
 for site,g in d.groupby('site',sort=True):
  for y,mode,brr in [('belong','base',True),('belong','adjusted',True),('life','base',False),('belong_item','base',False)]:
   r=fit(g,y,mode,reps,brr)
   if r is None:continue
   for k,n,G,b,se,sb,nlow in r:
    rows.append([db,site,mode,y,'individual_cluster',k,n,G,b,se,nlow])
    if brr:rows.append([db,site,mode,y,'individual_brr',k,n,G,b,sb,nlow])
  print(db,site,len(rows),flush=True)
 r=pd.DataFrame(rows,columns='db site mode outcome model term n clusters beta se nlow'.split());a.synth(r).to_csv(OUT/f'{db}_personal.csv',index=False);r.to_csv(OUT/f'{db}_personal_site.csv',index=False)
