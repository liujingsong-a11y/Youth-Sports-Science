"""Run at repo root on authorized 13 GSHS 2016-23 DTA files. Equal survey t intervals."""
import numpy as np,pandas as pd,pyreadstat as p
from pathlib import Path
from scipy.stats import t
names=dict(zip('de_age de_sex db_hungry pa_days pa_toschool pa_pe'.split(),'q1 q2 q6 q49 q50 q51'.split()))
cols='q1 q2 q6 q49 q50 q51 weight stratum psu'.split()
out=[]
for f in sorted(Path('data/raw/gshs').glob('*.dta')):
 _,m=p.read_dta(f,metadataonly=True)
 def fix(k):return names.get(k.lower(),k.lower())
 d,m=p.read_dta(f,usecols=[k for k in m.column_names if fix(k) in cols]);d.columns=list(map(fix,d.columns))
 g=d[cols].dropna();w=g.weight.to_numpy();assert w.min()>0
 y=g.q49.to_numpy()-1;Y=np.column_stack([y==0,y,y>=5]).astype(float)
 for mode in ['base','within','severe','regular','no_travel_control']:
  v=(g.q6.to_numpy()>=(4 if mode=='severe' else 3)).astype(float)
  a=(g.q51.to_numpy()>(2 if mode=='regular' else 1)).astype(float);b=(g.q50.to_numpy()>1).astype(float)
  if np.bincount((2*v+a).astype(int),minlength=4).min()<20:continue
  X=np.column_stack([np.ones(len(g)),a,v,a*v,pd.get_dummies(g.q1,drop_first=True),g.q2==2])
  if mode!='no_travel_control':X=np.column_stack([X,b,b*v])
  if mode=='within':
   h=pd.factorize(pd.MultiIndex.from_frame(g[['stratum','psu']]))[0]
   X-=np.array([np.bincount(h,weights=j*w)/np.bincount(h,weights=w) for j in X.T]).T[h]
  G=(X.T*w)@X;inv=np.linalg.pinv(G);assert np.isclose((inv@G)[3,3],1)
  B=inv@(X.T*w)@Y
  for j,k in enumerate(['zero','days','fiveplus']):
   out.append([mode,k,len(g),v.sum(),B[1,j],B[1,j]+B[3,j],B[3,j]])
r=pd.DataFrame(out,columns='mode outcome n hungry less more diff'.split());res=[]
for (m,k),g in r.groupby(['mode','outcome']):
 x=g['diff'];n=len(x);b=x.mean();h=t.ppf(.975,n-1)*x.sem()
 res.append([m,k,n,g.n.sum(),g.hungry.sum(),g.less.mean(),g.more.mean(),b,b-h,b+h,(x<0).sum(),2*t.sf(abs(b/x.sem()),n-1)])
q=pd.DataFrame(res,columns='model outcome sites n hungry less more diff lo hi negative p'.split())
pv=q.p.sort_values();q.loc[pv.index,'holm']=np.minimum(1,np.maximum.accumulate(pv.values*np.arange(len(pv),0,-1)))
print(q.round(5).to_string(index=False));Path('results/gshs').mkdir(parents=True,exist_ok=True);q.to_csv('results/gshs/hunger.csv',index=False)
# Access contrasts with the same complete-case restriction
rows=[]
for f in sorted(Path('data/raw/gshs').glob('*.dta')):
 _,m=p.read_dta(f,metadataonly=True)
 d,m=p.read_dta(f,usecols=[k for k in m.column_names if fix(k) in cols]);d.columns=list(map(fix,d.columns));g=d[cols].dropna();w=g.weight.to_numpy()
 a=(g.q51.to_numpy()>1).astype(float);b=(g.q50.to_numpy()>1).astype(float)
 for mode in ['basic','within','severe']:
  v=(g.q6.to_numpy()>=(4 if mode=='severe' else 3)).astype(float)
  if v.sum()<50:continue
  X=np.column_stack([np.ones(len(g)),v,pd.get_dummies(g.q1,drop_first=True),g.q2==2])
  if mode=='within':
   h=pd.factorize(pd.MultiIndex.from_frame(g[['stratum','psu']]))[0]
   X-=np.array([np.bincount(h,weights=j*w)/np.bincount(h,weights=w) for j in X.T]).T[h]
  vals=np.linalg.pinv((X.T*w)@X)@(X.T*w)@np.column_stack([a,b,b-a,(1-a)*b,a*(1-b)])
  for k,x in zip(['pe','travel','gap','travel_only','pe_only'],vals[1]):rows.append([mode,k,x])
rr=pd.DataFrame(rows,columns=['mode','k','b']);s=[]
for (m,k),g in rr.groupby(['mode','k']):
 x=g.b;n=len(x);b=x.mean();h=t.ppf(.975,n-1)*x.sem();s.append([m,k,n,b,b-h,b+h,(x>0).sum(),2*t.sf(abs(b/x.sem()),n-1)])
q=pd.DataFrame(s,columns='mode metric sites b lo hi positive p'.split());pv=q.p.sort_values();q.loc[pv.index,'holm']=np.minimum(1,np.maximum.accumulate(pv.values*np.arange(len(pv),0,-1)))
print(q.round(4));q.to_csv('results/gshs/hunger_access.csv',index=False)
