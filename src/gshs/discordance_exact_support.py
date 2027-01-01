"""Nonparametric cell standardization and Shapley decomposition on observed common support."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
O=Path('results/gshs_discordance')
MP=dict(zip('de_age de_sex db_hungry pa_days pa_toschool pa_pe mh_lonely mh_friends pf_studentkind'.split(),'q1 q2 q6 q49 q50 q51 q22 q27 q54'.split()))
LIMIT=dict(q1=(3,7),q2=(1,2),q6=(1,5),q49=(1,8),q50=(1,8),q51=(1,6),q22=(1,5),q27=(1,4),q54=(1,5))
COL=list(LIMIT)+['weight','stratum','psu']
def fit(g,mode):
 p=g.q51.ge(4 if mode=='regular' else 2);c=g.q50.ge(6 if mode=='regular' else 2);g=g[p!=c].copy();g['p']=p[p!=c].astype(int)
 g['F']=g.q27.ge(2 if mode=='any_friend' else 4).astype(int);g['S']=g.q22.lt(3 if mode=='broad_lonely' else 4).astype(int)
 g['D']=pd.cut(g.q49-1,[-1,2,4,7],labels=False)
 g['A']=g.q1.ge(6).astype(int);g['H']=g.q6.ge(3).astype(int)
 cells=['q2','A','H','D']
 if mode=='fine':g['D']=g.q49-1
 if mode=='no_dose':cells.remove('D')
 before=len(g);ww=g.weight.sum();g['cell']=pd.factorize(pd.MultiIndex.from_frame(g[cells]))[0]
 keep=[]
 for k,h in g.groupby('cell'):
  ns=h.groupby('p').size().reindex([0,1],fill_value=0);fs=h.groupby('p').F.sum().reindex([0,1],fill_value=0)
  if ns.min()>=(8 if mode=='strict' else 5) and fs.min()>=3:keep.append(k)
 g=g[g.cell.isin(keep)].copy()
 if len(g)<150 or len(keep)<3:return
 g=g.reset_index(drop=True);w=g.weight.to_numpy(float);W=w.sum();F=g.F.to_numpy();S=g.S.to_numpy();P=g.p.to_numpy();inf=np.zeros((len(g),4));mu=np.zeros(4)
 # scenarios F0S0,F1S0,F0S1,F1S1; F=friend-rich prob, S=P(notlonely|friend-rich).
 for k,h in g.groupby('cell'):
  ix=h.index.to_numpy();mass=w[ix].sum();m=mass/W;f=[];s=[];df=[];ds=[]
  for a in [0,1]:
   j=ix[P[ix]==a];z=j[F[j]==1]
   fj=np.average(F[j],weights=w[j]);sj=np.average(S[z],weights=w[z]);f.append(fj);s.append(sj)
   x=np.zeros(len(ix));y=x.copy();jj=np.flatnonzero(P[ix]==a);zz=np.flatnonzero((P[ix]==a)&(F[ix]==1))
   x[jj]=w[j]*(F[j]-fj)/w[j].sum();y[zz]=w[z]*(S[z]-sj)/w[z].sum();df.append(x);ds.append(y)
  for j,(a,b) in enumerate([(0,0),(1,0),(0,1),(1,1)]):
   v=f[a]*s[b];mu[j]+=m*v
   inf[ix,j]=w[ix]/W*v+m*(s[b]*df[a]+f[a]*ds[b])
 inf-=w[:,None]/W*mu
 q=np.array([-1,0,0,1]);a=np.array([-.5,.5,-.5,.5]);b=q-a
 C=np.stack([q,a,b,a-b]);vals=C@mu;I=inf@C.T
 assert np.isclose(vals[0],vals[1]+vals[2])
 cl=pd.factorize(pd.MultiIndex.from_frame(g[['stratum','psu']]))[0];st=pd.factorize(g.stratum)[0];u=np.zeros((cl.max()+1,len(C)));np.add.at(u,cl,I);ss=np.zeros(len(u),int);ss[cl]=st
 for h in np.unique(ss):
  j=np.flatnonzero(ss==h);n=len(j)
  if n>1:u[j]=(u[j]-u[j].mean(0))*np.sqrt(n/(n-1))
 se=np.sqrt((u*u).sum(0))
 return [(k,len(g),before,len(keep),W/ww,float(v),float(z)) for k,v,z in zip(['total_joint','friend_quantity_component','conditional_nonlonely_component','friend_minus_conditional'],vals,se)]
rows=[]
for path in sorted(Path('data/raw/gshs').glob('*.dta')):
 d=pd.read_stata(path,convert_categoricals=False);d.columns=[MP.get(x.lower(),x.lower()) for x in d];g=d[COL].copy()
 for k,(lo,hi) in LIMIT.items():g[k]=g[k].where(g[k].between(lo,hi))
 g=g.dropna();g=g[g.weight>0]
 for mode in ['main','fine','strict','any_friend','broad_lonely','regular','no_dose']:
  a=fit(g,mode)
  if a:rows.extend([[path.stem,mode,*x] for x in a])
r=pd.DataFrame(rows,columns='site mode term n pre_n cells retained_weight beta se'.split());r.to_csv(O/'exact_support_site.csv',index=False)
out=[]
for (mode,term),g in r.groupby(['mode','term']):
 n=len(g)
 if n<5:continue
 x=g.beta;se=x.std(ddof=1)/np.sqrt(n);h=t.ppf(.975,n-1);m=x.mean()
 out.append([mode,term,n,g.n.sum(),g.pre_n.sum(),g.retained_weight.mean(),m,m-h*se,m+h*se,2*t.sf(abs(m/se),n-1),int((x>0).sum())])
s=pd.DataFrame(out,columns='mode term sites n pre_n mean_retention beta lo hi p positive'.split());s['holm']=np.nan
for _,g in s.groupby('mode'):
 p=g.p.sort_values();s.loc[p.index,'holm']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(len(p),0,-1)))
s.to_csv(O/'exact_support_summary.csv',index=False,float_format='%.10g');print(s.to_string(index=False))
# Geographic/time and largest-sample sensitivity, equal-survey estimates.
rows=[]
g=r[(r['mode']=='main')&(r.term=='total_joint')]
for subset,h in [('all',g),('exclude_argentina',g[~g.site.str.startswith('Argentina')]),('2016_2018',g[g.site.str[-4:].astype(int)<=2018]),('2019_2023',g[g.site.str[-4:].astype(int)>=2019])]:
 x=h.beta;n=len(x);se=x.std(ddof=1)/np.sqrt(n);c=t.ppf(.975,n-1)*se
 rows.append([subset,n,h.n.sum(),x.mean(),x.mean()-c,x.mean()+c,2*t.sf(abs(x.mean()/se),n-1)])
pd.DataFrame(rows,columns='subset sites n beta lo hi p'.split()).to_csv(O/'exact_support_sensitivity.csv',index=False,float_format='%.10g')
