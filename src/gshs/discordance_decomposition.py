"""Descriptive standardization and two-factor decomposition of joint social outcome.
Not causal mediation; survey-level estimates from exclusive PE vs active travel profiles.
"""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.special import expit
from scipy.stats import t
from scipy.optimize import minimize_scalar
O=Path('results/gshs_discordance');O.mkdir(parents=True,exist_ok=True)
MP=dict(zip('de_age de_sex db_hungry pa_days pa_toschool pa_pe mh_lonely mh_friends pf_studentkind'.split(),'q1 q2 q6 q49 q50 q51 q22 q27 q54'.split()))
LIMIT=dict(q1=(3,7),q2=(1,2),q6=(1,5),q49=(1,8),q50=(1,8),q51=(1,6),q22=(1,5),q27=(1,4),q54=(1,5))
COL=list(LIMIT)+['weight','stratum','psu']
def dum(x,levels):
 a=(x[:,None]==np.array(levels)[None,:]).astype(float)
 return a[:,(a.sum(0)>0)&(a.sum(0)<len(a))]
def logfit(X,y,w):
 b=np.zeros(X.shape[1]);mask=w>0
 if not mask.any():return
 if np.linalg.matrix_rank(X[mask])<X.shape[1]:return
 def ll(b):
  z=X@b;return np.sum(w*(y*z-np.logaddexp(0,z)))
 for _ in range(75):
  p=expit(X@b);H=X.T@(X*(w*p*(1-p))[:,None]);score=X.T@(w*(y-p))
  try:step=np.linalg.solve(H,score)
  except np.linalg.LinAlgError:return
  l=ll(b);scale=1.
  while ll(b+scale*step)<l-1e-9 and scale>1e-6:scale*=.5
  b+=scale*step
  if np.max(np.abs(scale*step))<1e-7:break
 else:return
 if np.max(np.abs(b))>20:return
 p=expit(X@b);H=X.T@(X*(w*p*(1-p))[:,None])
 try:inf=(w*(y-p))[:,None]*(X@np.linalg.inv(H))
 except np.linalg.LinAlgError:return
 return b,inf
def design(g,mode,p):
 C=[np.ones(len(g)),p,dum(g.q1.to_numpy(),range(4,8)),g.q2.eq(2).to_numpy(float),dum(g.q6.to_numpy(),range(2,6))]
 if mode!='no_dose':C.append(dum(g.q49.to_numpy(),range(2,9)))
 if mode=='peer_adjust':C.append(dum(g.q54.to_numpy(),range(2,6)))
 return np.column_stack(C)
def fit(g,mode):
 p=g.q51.ge(4 if mode=='regular' else 2).to_numpy();c=g.q50.ge(6 if mode=='regular' else 2).to_numpy()
 g=g[p!=c].copy();p=p[p!=c].astype(float)
 if len(g)<200 or np.bincount(p.astype(int),minlength=2).min()<30:return None
 w=g.weight.to_numpy(float);w/=w.mean()
 X=design(g,mode,p)
 ps=logfit(X[:,[i for i in range(X.shape[1]) if i!=1]],p,w)
 if ps is None:return
 prop=expit(X[:,[i for i in range(X.shape[1]) if i!=1]]@ps[0]);outside=np.average((prop<.1)|(prop>.9),weights=w)
 pre=len(g)
 if mode=='overlap':
  keep=(prop>=.1)&(prop<=.9);g=g[keep].copy();p=p[keep];w=w[keep];X=design(g,mode,p)
 if len(g)<200 or np.bincount(p.astype(int),minlength=2).min()<30:return
 F=g.q27.ge(2 if mode=='any_friend' else 4).to_numpy(float)
 S=g.q22.lt(3 if mode=='broad_lonely' else 4).to_numpy(float)
 if np.bincount((p*4+F*2+S).astype(int),minlength=8).min()<5:return
 f=logfit(X,F,w);s=logfit(X,S,w*F)
 if f is None or s is None:return
 b,IF=f;b2,IS=s
 Z=[];FF=[];SS=[]
 for k in [0,1]:
  xx=X.copy();xx[:,1]=k;Z.append(xx);FF.append(expit(xx@b));SS.append(expit(xx@b2))
 W=w/w.sum();val=[];inf=[]
 def append(mu,df,ds):
  m=W@mu
  val.append(m);inf.append(W*(mu-m)+IF@df+IS@ds)
 for i,j in [(0,0),(1,0),(0,1),(1,1)]:
  fi,sj=FF[i],SS[j]
  append(fi*sj,Z[i].T@(W*sj*fi*(1-fi)),Z[j].T@(W*fi*sj*(1-sj)))
 for i in [0,1]:
  fi=FF[i];append(fi,Z[i].T@(W*fi*(1-fi)),np.zeros(X.shape[1]))
 for j in [0,1]:
  sj=SS[j];append(sj,np.zeros(X.shape[1]),Z[j].T@(W*sj*(1-sj)))
 # scenarios then equal averaging of path order (Shapley algebra)
 q=np.zeros(8);q[0]=-1;q[3]=1
 a=np.array([-.5,.5,-.5,.5,0,0,0,0]);b=q-a
 e=np.eye(8)
 C=np.stack([e[0],e[3],q,a,b,a-b,e[5]-e[4],e[7]-e[6]])
 N=['travel_only_joint','pe_only_joint','total_joint','friend_quantity_component','conditional_nonlonely_component','friend_minus_conditional','friend_rich_difference','conditional_nonlonely_difference']
 vals=C@np.array(val);I=np.array(inf).T@C.T
 assert abs(vals[2]-(vals[3]+vals[4]))<1e-10
 # stratified PSU scores, singleton strata uncentered as sensitivity convention
 cl=pd.factorize(pd.MultiIndex.from_frame(g[['stratum','psu']]))[0];st=pd.factorize(g.stratum)[0];G=int(cl.max()+1)
 u=np.zeros((G,len(N)));np.add.at(u,cl,I);ss=np.zeros(G,int);ss[cl]=st
 for h in np.unique(ss):
  z=np.flatnonzero(ss==h);n=len(z)
  if n>1:u[z]=(u[z]-u[z].mean(0))*np.sqrt(n/(n-1))
 se=np.sqrt((u*u).sum(0));return [(k,len(g),int(p.sum()),int((1-p).sum()),G,pre,outside,est,v) for k,est,v in zip(N,vals,se) if v>0 and np.isfinite(v)]
rows=[]
for path in sorted(Path('data/raw/gshs').glob('*.dta')):
 d=pd.read_stata(path,convert_categoricals=False);d.columns=[MP.get(x.lower(),x.lower()) for x in d];g=d[COL].copy()
 for k,(lo,hi) in LIMIT.items():g[k]=g[k].where(g[k].between(lo,hi))
 g=g.dropna();g=g[g.weight>0]
 for mode in ['main','overlap','any_friend','broad_lonely','regular','no_dose','peer_adjust']:
  a=fit(g,mode)
  if a:rows.extend([[path.stem,mode,*x] for x in a])
 print(path.stem,len(rows),flush=True)
r=pd.DataFrame(rows,columns='site mode term n pe_only travel_only psu pre_overlap outside_weighted beta se'.split());r.to_csv(O/'decomp_site.csv',index=False)
out=[]
for (mode,term),g in r.groupby(['mode','term']):
 if len(g)<5:continue
 x=g.beta.to_numpy();v=g.se.to_numpy()**2;n=len(x)
 def reml(tau):
  w=1/(v+tau);m=np.average(x,weights=w);return .5*(np.log(v+tau).sum()+np.log(w.sum())+np.sum(w*(x-m)**2))
 tau=minimize_scalar(reml,bounds=(0,max(1e-8,10*x.var()+v.max())),method='bounded',options={'xatol':1e-12}).x
 w=1/(v+tau);m=np.average(x,weights=w);s=np.sqrt(max(1,np.sum(w*(x-m)**2)/(n-1))/w.sum());h=t.ppf(.975,n-1);eq=x.mean();es=x.std(ddof=1)/np.sqrt(n)
 out.append([mode,term,n,g.n.sum(),eq,eq-h*es,eq+h*es,2*t.sf(abs(eq/es),n-1),m,m-h*s,m+h*s,2*t.sf(abs(m/s),n-1),np.sqrt(tau),int((x>0).sum()),g.outside_weighted.mean()])
d=pd.DataFrame(out,columns='mode term sites n eq eq_lo eq_hi eq_p re re_lo re_hi re_p tau positive mean_outside'.split())
d['holm']=np.nan
for mode,g in d.groupby('mode'):
 ix=g.index[g.term.isin(['total_joint','friend_quantity_component','conditional_nonlonely_component','friend_minus_conditional','friend_rich_difference','conditional_nonlonely_difference'])];p=d.loc[ix,'eq_p'].sort_values();d.loc[p.index,'holm']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(len(p),0,-1)))
d.to_csv(O/'decomp_summary.csv',index=False,float_format='%.10g');print(d.to_string(index=False))
