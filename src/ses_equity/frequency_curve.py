"""Exact ordinal frequency levels, survey-weighted fixed effects; exploratory shape discovery/replication."""
import sys
from pathlib import Path
import numpy as np,pandas as pd
import analyze as a
O=Path('results/ses_curve');O.mkdir(parents=True,exist_ok=True)
def contrast_matrix(k):
 x=np.arange(k+1,dtype=float);c={}
 for v in range(k+1):
  q=np.zeros(k+1);q[v]=1;c[f'gap_{v}']=q
 for v in range(1,k+1):
  q=np.zeros(k+1);q[v]=1;q[0]=-1;c[f'vs0_{v}']=q
 for v in range(1,k+1):
  q=np.zeros(k+1);q[v]=1;q[v-1]=-1;c[f'adjacent_{v}']=q
 c['linear_slope']=(x-x.mean())/np.sum((x-x.mean())**2)
 for j in range(2,k-1):
  M=np.column_stack([np.ones(k+1),x,np.maximum(x-j,0)])
  H=np.linalg.pinv(M)
  c[f'hinge_{j}']=H[2];c[f'pre_{j}']=H[1];c[f'post_{j}']=H[1]+H[2]
 q=np.zeros(k+1);q[0]=-.5;q[1]=-.5;cut=(6 if k==10 else 5 if k==7 else 4);q[cut:]=1/(k+1-cut);c['high_minus_low']=q
 return c
def fit(g,y,mode,reps,seed,strict=False,continuous=False):
 need=[y,'scat','age','male','w','x']+reps
 if mode=='timing':need+=['before','after']
 z=g.dropna(subset=need).copy()
 z=z[z.scat.isin([0,2])&z.w.gt(0)]
 if mode=='timing':
  z['bef']=a.valid(z.before,1,6)-1;z['aft']=a.valid(z.after,1,6)-1
  z=z.dropna(subset=['bef','aft'])
 group=z.groupby('cluster')
 z=z[group.cluster.transform('size').ge(5)&group.scat.transform('nunique').eq(2)]
 if strict:
  # every included cluster must contain both low and high SES and at least two observed PA levels
  z=z[z.groupby('cluster').x.transform('nunique').ge(2)]
 n=len(z);G=z.cluster.nunique()
 if n<400 or G<20:return []
 z=z.sort_values('cluster',kind='stable');f=z.cluster.to_numpy();starts=np.r_[0,np.flatnonzero(f[1:]!=f[:-1])+1];ix=np.cumsum(np.r_[0,(f[1:]!=f[:-1]).astype(int)])
 s=z.scat.eq(2).to_numpy(float);w0=z.w.to_numpy(float);age=z.age.to_numpy(float).copy();sex=z.male.to_numpy(float).copy()
 age-=np.average(age,weights=w0);sex-=np.average(sex,weights=w0)
 v=z.x.to_numpy(int);K=10 if reps else 7
 Y=z[y].to_numpy(float);sd=np.sqrt(np.average((Y-np.average(Y,weights=w0))**2,weights=w0)) if y in ['social','life'] else 1.
 if sd<=0:return []
 Y/=sd
 def cell(v,k):return int(z.assign(v=v).groupby(['scat','v']).size().reindex(pd.MultiIndex.from_product([[0,2],range(k+1)]),fill_value=0).min())
 if mode=='sum':
  mn=cell(v,K)
  if mn<10:return []
  D=(v[:,None]==np.arange(1,K+1)).astype(float)
  X=np.column_stack([s,D,s[:,None]*D,age,sex,age*s,sex*s,age*v,sex*v])
  C=np.zeros((K+1,X.shape[1]));C[:,0]=1;C[1:,K+1:2*K+1]=np.eye(K)
  cs=contrast_matrix(K);terms={name:q@C for name,q in cs.items()}
 else:
  b=z.bef.to_numpy(int);h=z.aft.to_numpy(int);mn=min(cell(b,5),cell(h,5))
  if mn<10:return []
  B=(b[:,None]==np.arange(1,6)).astype(float);H=(h[:,None]==np.arange(1,6)).astype(float)
  X=np.column_stack([s,B,H,s[:,None]*B,s[:,None]*H,age,sex,age*s,sex*s,age*b,sex*b,age*h,sex*h])
  # Difference from 0 in each time domain, holding the other constant; intercept cancels.
  cb=np.zeros((6,X.shape[1]));ch=cb.copy();cb[1:,11:16]=np.eye(5);ch[1:,16:21]=np.eye(5)
  terms={}
  for name,q in contrast_matrix(5).items():
   if name.startswith('gap_') or name=='high_minus_low':continue
   terms['before_'+name]=q@cb;terms['after_'+name]=q@ch
  terms['after_minus_before_slope']=terms['after_linear_slope']-terms['before_linear_slope']
  terms['after_minus_before_endpoint']=terms['after_vs0_5']-terms['before_vs0_5']
 def calc(w):
  den=np.add.reduceat(w,starts)
  if (den<=0).any():return
  A=X-(np.add.reduceat(X*w[:,None],starts,axis=0)/den[:,None])[ix]
  B=Y-(np.add.reduceat(Y*w,starts)/den)[ix]
  gram=A.T@(w[:,None]*A);rhs=A.T@(w*B)
  try:b=np.linalg.solve(gram,rhs)
  except np.linalg.LinAlgError:return
  return b if np.isfinite(b).all() else None
 full=calc(w0)
 if full is None:return []
 rr=[]
 if reps:
  for r in reps:
   q=calc(z[r].to_numpy(float))
   if q is not None:rr.append(q)
  if len(rr)!=80:return []
  deltas=np.array(rr)-full;V=deltas.T@deltas/20;method='BRR'
 else:
  rng=np.random.default_rng(seed)
  for r in range(120):
   q=calc(w0*rng.exponential(size=G)[ix])
   if q is not None:rr.append(q)
  if len(rr)<110:return []
  V=np.cov(np.asarray(rr),rowvar=False);method='cluster_multiplier'
 return [(v,method,n,G,float(c@full),float(np.sqrt(max(0,c@V@c))),mn,len(rr)) for v,c in terms.items() if np.isfinite(c@V@c)]
def run(db):
 d,reps,high=a.load(db);rows=[]
 for si,(site,g) in enumerate(d.groupby('site',sort=True)):
  g=a.prepare(g,db,high)
  if len(g)<400:continue
  for mode,y in [('sum','social'),('sum','life')]+([('timing','social')] if reps else []):
   r=fit(g,y,mode,reps,20270102+si)
   rows.extend([[db,str(site),mode,y,*v] for v in r])
  print(db,site,len(rows),flush=True)
 r=pd.DataFrame(rows,columns='db site mode outcome term method n clusters beta se mincell replicates'.split())
 r.to_csv(O/f'{db}_site.csv',index=False)
 a.synth(r).to_csv(O/f'{db}_summary.csv',index=False)
 print('DONE',db,len(d),len(r),flush=True)
if __name__=='__main__':
 for db in sys.argv[1:]:run(db)
