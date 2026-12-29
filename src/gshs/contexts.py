"""From repository root, authorized .dta files under data/raw/gshs. No microdata exported."""
import pandas as pd,numpy as np,pyreadstat as p
from pathlib import Path
from scipy.stats import t
names=dict(zip('de_age de_sex pa_days pa_toschool pa_pe'.split(),'q1 q2 q49 q50 q51'.split()))
cols='q1 q2 q49 q50 q51 weight stratum psu'.split()
out=[];extra=[]
for f in sorted(Path('data/raw/gshs').glob('*.dta')):
 _,m=p.read_dta(f,metadataonly=True)
 fix=lambda k:names.get(k.lower(),k.lower())
 keys=[k for k in m.column_names if fix(k) in cols]
 d,m=p.read_dta(f,usecols=keys);d.columns=list(map(fix,d.columns))
 for k in keys:
  if fix(k) in cols[2:5]:assert m.variable_value_labels[k][1].startswith('0')
 g=d[cols].dropna();w=g.weight.to_numpy();assert w.min()>0
 y=g.q49.to_numpy()-1;Y=np.column_stack([y==0,y<=1,y>=5,y==7,y]).astype(float)
 for mod in ['base','within','regular','national']:
  if mod=='national' and f.stem.startswith(('Rodrigues','Wallis')):continue
  a=(g.q51.to_numpy()> (2 if mod=='regular' else 1)).astype(float);b=(g.q50.to_numpy()>(3 if mod=='regular' else 1)).astype(float)
  X=np.column_stack([np.ones(len(g)),a,b,a*b,pd.get_dummies(g.q1,drop_first=True),g.q2==2])
  Z=Y
  if mod=='within':
   h=pd.factorize(pd.MultiIndex.from_frame(g[['stratum','psu']]))[0]
   def dm(M):return M-np.array([np.bincount(h,weights=j*w)/np.bincount(h,weights=w) for j in M.T]).T[h]
   X=dm(X);Z=dm(Y)
  G=(X.T*w)@X;inv=np.linalg.pinv(G);assert np.allclose((inv@G)[1:4,1:4],np.eye(3))
  B=inv@(X.T*w)@Z
  if mod=='base':
   from scipy.special import expit
   beta=np.zeros(X.shape[1])
   for _ in range(80):
    u=expit(X@beta);step=np.linalg.pinv((X.T*(w*u*(1-u)))@X)@(X.T@(w*(Y[:,0]-u)))
    beta+=step
    if max(abs(step))<1e-8:break
   else:raise ValueError(f)
   offset=X@beta-X[:,1:4]@beta[1:4]
   p0,pa,pb,pab=[np.average(expit(offset+j),weights=w) for j in [0,beta[1],beta[2],beta[1:4].sum()]]
   assert 0<min(p0,pa,pb,pab) and max(p0,pa,pb,pab)<1
   extra.append([f.stem,p0,pa,pb,pab,pab-pa*pb/p0,np.log(pab*p0/pa/pb),pab-pa-pb+p0])
  for i,k in enumerate(['zero','atmost1','fiveplus','seven','days']):
   out.append([f.stem,mod,k,len(g),np.bincount((2*a+b).astype(int)).min(),B[1,i],B[2,i],B[3,i],B[1:4,i].sum()])
r=pd.DataFrame(out,columns='site model outcome n mincell pe travel interaction joint'.split());rows=[]
for (m,k),g in r.groupby(['model','outcome']):
 x=g.interaction;mu=x.mean();hw=t.ppf(.975,len(x)-1)*x.sem()
 rows.append([m,k,len(g),g.n.sum(),g.mincell.min(),g.pe.mean(),g.travel.mean(),g.joint.mean(),mu,mu-hw,mu+hw,(x>0).sum(),2*t.sf(abs(mu/x.sem()),len(x)-1)])
q=pd.DataFrame(rows,columns='model outcome sites n mincell pe travel joint interaction lo hi positive p'.split());pv=q.p.sort_values();q.loc[pv.index,'holm']=np.minimum(1,np.maximum.accumulate(pv.values*np.arange(len(pv),0,-1)))
print(q.round(4).to_string(index=False));print(r.query("model=='base' and outcome=='zero'").round(3).to_string(index=False));q.to_csv('results/gshs/contexts.csv',index=False)

u=pd.DataFrame(extra,columns='site neither pe travel both residual logratio additive'.split())
s=[]
for name,g in [('all',u),('exclude_two',u[~u.site.str.startswith(('Thailand','Wallis'))])]:
 for k in u.columns[1:]:
  x=g[k];mu=x.mean();hw=t.ppf(.975,len(x)-1)*x.sem();s.append([name,k,mu,mu-hw,mu+hw])
s=pd.DataFrame(s,columns=['subset','metric','mean','lo','hi']);print(s.round(5));s.to_csv('results/gshs/context_scale.csv',index=False)
