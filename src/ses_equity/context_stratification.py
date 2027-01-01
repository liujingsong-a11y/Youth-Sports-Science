"""Cross-fitted school activity stratification; exploratory, no causal interpretation."""
import sys
from pathlib import Path
import numpy as np,pandas as pd
import analyze as a
O=Path('results/ses_stratification');O.mkdir(parents=True,exist_ok=True)
def wstd(x,w):
 m=np.average(x,weights=w); sd=np.sqrt(np.average((x-m)**2,weights=w))
 return (x-m)/sd if sd>1e-8 else np.full(len(x),np.nan)
def peers(g,seed,minimum):
 g=g.dropna(subset=['ses','x','male','age','w']).copy()
 if len(g)<400:return g.iloc[:0]
 w=g.w.to_numpy(float);x=g.x.to_numpy(float);s=wstd(g.ses.to_numpy(float),w);xx=wstd(x,w)
 cl=pd.factorize(g.cluster)[0]
 h=np.random.default_rng(seed).integers(0,2,len(g)); selfid=cl*2+h; other=cl*2+1-h; size=2*(cl.max()+1)
 den=np.bincount(selfid,weights=w,minlength=size); count=np.bincount(selfid,minlength=size)
 def m(v):
  return np.divide(np.bincount(selfid,weights=w*v,minlength=size),den,out=np.full(size,np.nan),where=den>0)
 mx,ms=m(xx),m(s);vx=np.maximum(m(xx**2)-mx**2,0);vs=np.maximum(m(s**2)-ms**2,0)
 cov=m(xx*s)-mx*ms
 # slope per peer SES SD, preserving PA dispersion; no small variance division
 stress=np.divide(cov,np.sqrt(vs),out=np.full(size,np.nan),where=vs>.04)
 hist=np.zeros((size,int(x.max())+1));np.add.at(hist,(selfid,x.astype(int)),w)
 cum=hist.cumsum(1)-.5*hist
 rank=np.divide(cum[other,x.astype(int)],den[other],out=np.full(len(g),np.nan),where=den[other]>0)
 g['peer_mean']=mx[other];g['peer_ses']=ms[other];g['peer_disp']=np.sqrt(vx)[other];g['peer_sesdisp']=np.sqrt(vs)[other];g['peer_strat']=stress[other];g['peer_male']=m(g.male.to_numpy(float))[other];g['rank']=rank;g['half']=selfid
 g=g[count[other]>=minimum].dropna(subset=['peer_mean','peer_ses','peer_disp','peer_sesdisp','peer_strat','peer_male','rank']).copy()
 if g.empty:return g
 for v in ['peer_mean','peer_ses','peer_disp','peer_sesdisp','peer_strat','peer_male']:
  g[v]=wstd(g[v].to_numpy(float),g.w.to_numpy(float))
 return g
def fit(g,y,reps,mode,seed):
 if g.empty:return []
 need=[y,'rank','peer_mean','peer_ses','peer_disp','peer_sesdisp','peer_strat','peer_male','scat','age','male','x','w']+reps
 z=g.dropna(subset=need);z=z[z.scat.isin([0,2])].copy()
 z=z[z.groupby('half').scat.transform('nunique').eq(2)&z.groupby('half').scat.transform('size').ge(4)].sort_values('half')
 n=len(z);G=z.cluster.nunique()
 if n<400 or G<20:return []
 s=z.scat.eq(2).to_numpy(float);x=z.x.to_numpy(float);w=z.w.to_numpy(float);x0=wstd(x,w);male=z.male.to_numpy(float)-np.average(z.male,weights=w);age=z.age.to_numpy(float)-np.average(z.age,weights=w)
 # Activity categorical to isolate relative rank and contextual interactions from absolute dose.
 D=(x[:,None]==np.arange(1,11 if reps else 8)).astype(float)
 # When a category is absent, remove it, but require activity variation.
 D=D[:,(D.sum(0)>0)&(D.sum(0)<n)]
 r=z['rank'].to_numpy(float)-.5
 cols=[s,*D.T,*(s[:,None]*D).T,male,age,s*male,s*age,x0*male,x0*age,r,s*r]
 names={'rank_low':{len(cols)-2:1},'rank_high':{len(cols)-2:1,len(cols)-1:1},'rank_gap':{len(cols)-1:1}}
 for v in ['peer_mean','peer_ses','peer_disp','peer_sesdisp','peer_strat','peer_male']:
  p=z[v].to_numpy(float);j=len(cols);cols.extend([s*p,x0*p,s*x0*p])
  names[v+'_gap_at_mean']={j:1};names[v+'_triple']={j+2:1}
 X=np.column_stack(cols);Y=z[y].to_numpy(float);Y=wstd(Y,w)
 if not np.isfinite(Y).all():return []
 f=z.half.to_numpy();starts=np.r_[0,np.flatnonzero(f[1:]!=f[:-1])+1];ix=np.cumsum(np.r_[0,(f[1:]!=f[:-1]).astype(int)])
 def calc(w):
  den=np.add.reduceat(w,starts)
  if (den<=0).any():return
  A=X-(np.add.reduceat(X*w[:,None],starts,axis=0)/den[:,None])[ix]
  B=Y-(np.add.reduceat(Y*w,starts)/den)[ix]
  gram=A.T@(w[:,None]*A)
  try:inv=np.linalg.inv(gram);b=inv@(A.T@(w*B))
  except np.linalg.LinAlgError:return
  return b,A,B,inv
 v=calc(w)
 if v is None:return []
 b,A,B,inv=v
 if not np.isfinite(b).all():return []
 if mode=='main' and reps:
  rr=[]
  for q in reps:
   v=calc(z[q].to_numpy(float))
   if v is None:break
   rr.append(v[0])
  if len(rr)!=80:return []
  dd=np.asarray(rr)-b;V=dd.T@dd/20;method='BRR_fixed_context'
 else:
  ci=pd.factorize(z.cluster)[0];score=np.zeros((G,X.shape[1]));np.add.at(score,ci,A*(w*(B-A@b))[:,None])
  V=inv@(score.T@score)@inv*G/(G-1)*(n-1)/max(1,n-X.shape[1]-len(starts));method='cluster'
 out=[]
 for term,cs in names.items():
  c=np.zeros(len(b))
  for k,v in cs.items():c[k]=v
  val=c@b;se=np.sqrt(max(0,c@V@c))
  if np.isfinite(val) and np.isfinite(se) and se>0:out.append((term,method,n,G,val,se))
 return out
def run(db):
 d,reps,high=a.load(db);rows=[];audit=[]
 for i,(site,g) in enumerate(d.groupby('site',sort=True)):
  g=a.prepare(g,db,high)
  if len(g)<400:continue
  for mode,t,minimum in [('main',20270102,10 if reps else 6),('alternate',20270103,12 if reps else 7)]:
   z=peers(g,t,minimum)
   if z.empty:continue
   audit.append([db,site,mode,len(g),len(z),z.cluster.nunique()])
   for y in ['social','life'] if mode=='main' else ['social']:
    for r in fit(z,y,reps,mode,t):rows.append([db,site,mode,y,*r])
  print(db,site,len(rows),flush=True)
 r=pd.DataFrame(rows,columns='db site mode outcome term method n clusters beta se'.split());r.to_csv(O/f'{db}_site.csv',index=False);a.synth(r).to_csv(O/f'{db}_summary.csv',index=False)
 pd.DataFrame(audit,columns='db site mode n_pre n_peer clusters'.split()).to_csv(O/f'{db}_audit.csv',index=False)
 print('DONE',db,len(d),len(r),flush=True)
if __name__=='__main__':
 for db in sys.argv[1:]:run(db)
