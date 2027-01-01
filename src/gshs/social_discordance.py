"""Survey-weighted GSHS sport-domain and friendship/loneliness discordance analysis."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
from scipy.optimize import minimize_scalar
O=Path('results/gshs_discordance');O.mkdir(parents=True,exist_ok=True)
MP=dict(zip('de_age de_sex db_hungry pa_days pa_toschool pa_pe mh_lonely mh_friends pf_studentkind'.split(),'q1 q2 q6 q49 q50 q51 q22 q27 q54'.split()))
COL='q1 q2 q6 q49 q50 q51 q22 q27 q54 weight stratum psu'.split()
LIMIT=dict(q1=(3,7),q2=(1,2),q6=(1,5),q49=(1,8),q50=(1,8),q51=(1,6),q22=(1,5),q27=(1,4),q54=(1,5))
def dummies(x,levels):return (x[:,None]==np.array(levels)[None,:]).astype(float)
def survey_fit(X,Y,w,cl,st,fe=False):
 # WLS, Taylor-linearized strata/PSU sandwich. For singleton strata use uncentered score.
 if fe:
  den=np.bincount(cl,weights=w)
  def dm(M):
   z=np.zeros((len(den),M.shape[1]));np.add.at(z,cl,M*w[:,None]);return M-z[cl]/den[cl,None]
  X=dm(X);Y=dm(Y)
  keep=np.sqrt((w[:,None]*X**2).sum(0))>1e-8
  if not keep[:5].all():return
  X=X[:,keep]
 gram=X.T@(X*w[:,None])
 if np.linalg.matrix_rank(gram)<len(gram):return
 inv=np.linalg.inv(gram);B=inv@(X.T@(Y*w[:,None]));E=Y-X@B
 G=cl.max()+1;K=X.shape[1];J=Y.shape[1]
 scores=np.zeros((G,K,J));np.add.at(scores,cl,X[:,:,None]*(w[:,None,None]*E[:,None,:]))
 strata=np.zeros(G,dtype=int);strata[cl]=st
 for s in np.unique(strata):
  ix=np.flatnonzero(strata==s);n=len(ix)
  if n>1:scores[ix]=(scores[ix]-scores[ix].mean(0))*np.sqrt(n/(n-1))
 influence=np.einsum('ik,gkj->gij',inv,scores)
 if fe:
  b=np.zeros((len(keep),J));b[keep]=B;z=np.zeros((G,len(keep),J));z[:,keep]=influence;B=b;influence=z
 return B,influence
def run(g,mode):
 x=g.q49.to_numpy(int);p=(g.q51.to_numpy()>= (4 if mode=='regular' else 2)).astype(float);c=(g.q50.to_numpy()>= (6 if mode=='regular' else 2)).astype(float)
 f=(g.q27.to_numpy()>= (2 if mode=='any_friend' else 4)).astype(float)
 l=(g.q22.to_numpy()>=(3 if mode=='broad_lonely' else 4)).astype(float)
 y=np.column_stack([l,1-f,l*f,l*(1-f),(1-l)*(1-f),(1-l)*f])
 w=g.weight.to_numpy();w=w/w.mean();st=pd.factorize(g.stratum)[0];cl=pd.factorize(pd.MultiIndex.from_frame(g[['stratum','psu']]))[0]
 age=dummies(g.q1.to_numpy(),range(4,8));sex=(g.q2.to_numpy()==2).astype(float);hunger=dummies(g.q6.to_numpy(),range(2,6));dose=dummies(x,range(2,9))
 C=np.column_stack([age,sex,hunger]+([] if mode=='no_dose' else [dose]))
 if mode=='peer_adjust':C=np.column_stack([C,dummies(g.q54.to_numpy(),range(2,6))])
 if np.bincount((4*f+2*p+c).astype(int),minlength=8).min()<10:return []
 # Joint outcome probability models. No PE*commute interaction in main specification.
 X=np.column_stack([p,c,np.ones(len(g)),C])
 # For FE omit intercept explicitly to avoid zero column.
 if mode in ['profile','profile_within']:X=np.column_stack([p,c,p*c,np.ones(len(g)),C])
 if mode in ['within','profile_within']:X=X[:,[i for i in range(X.shape[1]) if i!=(3 if mode=='profile_within' else 2)]]
 ans=survey_fit(X,y,w,cl,st,mode in ['within','profile_within'])
 out=[]
 def add(term,b,u):
  se=np.sqrt(np.sum(u*u))
  if np.isfinite(b) and np.isfinite(se) and se>0:out.append((term,len(g),int(cl.max()+1),b,se))
 if ans:
  B,U=ans
  for j,k in enumerate(['lonely','few_friends','lonely_many','lonely_few','notlonely_few','notlonely_many']):
   add('pe_'+k,B[0,j],U[:,0,j]);add('travel_'+k,B[1,j],U[:,1,j]);add('pe_minus_travel_'+k,B[0,j]-B[1,j],U[:,0,j]-U[:,1,j])
 # Model loneliness conditional on friend richness allowing activity/age/sex/hunger moderation.
 X=np.column_stack([p,c,p*f,c*f,f,C,C*f[:,None],np.ones(len(g))])
 if mode in ['profile','profile_within']:X=np.column_stack([X[:,:-1],p*c,p*c*f,np.ones(len(g))])
 if mode in ['within','profile_within']:X=X[:,:-1]
 ans=survey_fit(X,l[:,None],w,cl,st,mode in ['within','profile_within'])
 if ans:
  B,U=ans;B=B[:,0];U=U[:,:,0]
  for name,j,k in [('pe',0,2),('travel',1,3)]:
   add(name+'_lonely_few_cond',B[j],U[:,j]);add(name+'_lonely_many_cond',B[j]+B[k],U[:,j]+U[:,k]);add(name+'_friend_interaction',B[k],U[:,k])
  add('pe_minus_travel_lonely_many_cond',B[0]+B[2]-B[1]-B[3],U[:,0]+U[:,2]-U[:,1]-U[:,3])
  add('pe_minus_travel_friend_interaction',B[2]-B[3],U[:,2]-U[:,3])
 return out
rows=[];audit=[]
for file in sorted(Path('data/raw/gshs').glob('*.dta')):
 d=pd.read_stata(file,convert_categoricals=False);d.columns=[MP.get(c.lower(),c.lower()) for c in d];g=d[COL].copy()
 for c,(lo,hi) in LIMIT.items():g[c]=g[c].where(g[c].between(lo,hi))
 g=g.dropna();g=g[g.weight>0];w=g.weight.to_numpy()
 st=g.groupby('stratum').psu.nunique();q=g.q22>=4;f=g.q27>=4
 audit.append([file.stem,len(d),len(g),len(st),int((st==1).sum()),g.groupby(['stratum','psu']).ngroups,*[np.average(z,weights=w) for z in [q,f,q&f,q&~f,~q&~f,~q&f]],int(q.sum()),int((q&f).sum())])
 for mode in ['main','within','profile','profile_within','regular','any_friend','broad_lonely','no_dose','peer_adjust']:
  for r in run(g,mode):rows.append([file.stem,mode,*r])
r=pd.DataFrame(rows,columns='site mode term n psu beta se'.split());r.to_csv(O/'site.csv',index=False)
pd.DataFrame(audit,columns='site raw complete strata singleton_strata psu lonely threeplus lonely_threeplus lonely_fewer notlonely_fewer notlonely_threeplus event_lonely event_lonely_threeplus'.split()).to_csv(O/'audit.csv',index=False)
out=[]
for (mode,term),g in r.groupby(['mode','term']):
 n=len(g)
 if n<5:continue
 x=g.beta.to_numpy();v=g.se.to_numpy()**2
 def obj(tau):
  w=1/(v+tau);b=np.average(x,weights=w);return .5*(np.log(v+tau).sum()+np.log(w.sum())+np.sum(w*(x-b)**2))
 tau=minimize_scalar(obj,bounds=(0,max(1e-8,10*x.var()+v.max())),method='bounded',options={'xatol':1e-12}).x
 w=1/(v+tau);b=np.average(x,weights=w);se=np.sqrt(max(1,np.sum(w*(x-b)**2)/(n-1))/w.sum());c=t.ppf(.975,n-1)*se
 m=x.mean();h=t.ppf(.975,n-1)*x.std(ddof=1)/np.sqrt(n)
 loo=(x.sum()-x)/(n-1)
 out.append([mode,term,n,g.n.sum(),b,b-c,b+c,2*t.sf(abs(b/se),n-1),m,m-h,m+h,np.sqrt(tau),int((x<0).sum()),loo.min(),loo.max()])
s=pd.DataFrame(out,columns='mode term sites n beta lo hi p equal eq_lo eq_hi tau negative loo_min loo_max'.split())
s['holm_all']=np.nan
for mode,g in s.groupby('mode'):
 p=g.p.sort_values();s.loc[p.index,'holm_all']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(len(p),0,-1)))
s.to_csv(O/'summary.csv',index=False,float_format='%.10g')
print(s[(s['mode']=='main')&s.term.str.contains('cond|interaction|lonely_many$|few_friends$')].to_string(index=False))
