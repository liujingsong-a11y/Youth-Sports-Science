"""Exact category curves, shape discovery/validation, same-system sensitivity."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t,f
from scipy.linalg import null_space
O=Path('results/ses_curve');dbs=['HBSC2018','HBSC2022','PISA2022','PISA2025']
d=pd.concat([pd.read_csv(O/f'{db}_site.csv') for db in dbs],ignore_index=True)
r=pd.concat([pd.read_csv(O/f'{db}_summary.csv') for db in dbs],ignore_index=True)
def holm(p):
 p=np.asarray(p);i=np.argsort(p);v=np.empty(len(p));v[i]=np.minimum(1,np.maximum.accumulate(p[i]*np.arange(len(p),0,-1)));return v
r['holm_family']=np.nan
# Families per mode/outcome: slopes, high-low and adjacent changes, or shape changes, or timing contrasts.
for (db,mode,y),g in r.groupby(['db','mode','outcome']):
 for pattern in [r'^hinge_',r'^adjacent_',r'^vs0_',r'^gap_',r'^(linear_slope|high_minus_low)$',r'^after_minus_before_']:
  ix=g.index[g.term.str.match(pattern)]
  if len(ix):r.loc[ix,'holm_family']=holm(r.loc[ix,'p'])
r.to_csv(O/'combined_summary.csv',index=False,float_format='%.10g')
def curve(g,k):
 return g[g.term.str.match(r'^gap_\d+$')].pivot(index='site',columns='term',values='beta').reindex(columns=[f'gap_{i}' for i in range(k+1)]).dropna()
def hotelling(A):
 x=np.arange(A.shape[1]);Q=null_space(np.column_stack([np.ones(len(x)),x]).T)
 U=A.to_numpy()@Q;n,p=U.shape
 if n<=p:return (np.nan,np.nan,p,n-p)
 b=U.mean(0);S=np.cov(U,rowvar=False);T2=n*b@np.linalg.pinv(S)@b
 F=(n-p)/(p*(n-1))*T2
 return F,f.sf(F,p,n-p),p,n-p
shape=[];match=[];discover=[];curves=[]
for dataset in ['HBSC','PISA']:
 db=[x for x in dbs if x.startswith(dataset)];K=7 if dataset=='HBSC' else 10
 x=np.arange(K+1,dtype=float)
 for y in ['social','life']:
  gs=[d[(d.db==u)&(d.outcome==y)&d['mode'].eq('sum')] for u in db]
  A=[curve(g,K) for g in gs]
  for w,a in zip(db,A):
   F,p,df1,df2=hotelling(a);shape.append([w,y,len(a),F,p,df1,df2])
   for v,val in enumerate(a.mean().values):
    se=a.iloc[:,v].std(ddof=1)/np.sqrt(len(a));ci=t.ppf(.975,len(a)-1)*se
    curves.append([w,y,v,len(a),val,val-ci,val+ci])
  Z=A[0].mean().to_numpy()
  model=np.column_stack([np.ones(K+1),x]);base=np.sum((Z-model@np.linalg.lstsq(model,Z,rcond=None)[0])**2)
  candidates={}
  for j in range(2,K-1):
   M=np.column_stack([model,np.maximum(x-j,0)]);ss=np.sum((Z-M@np.linalg.lstsq(M,Z,rcond=None)[0])**2);candidates[j]=ss
  j=min(candidates,key=candidates.get)
  # Selected only on first wave point curve; replication on second wave same fixed knot.
  for w,g in zip(db,gs):
   q=r[(r.db==w)&r['mode'].eq('sum')&(r.outcome==y)&r.term.eq(f'hinge_{j}')]
   if len(q)==1:
    q=q.iloc[0];discover.append([dataset,y,db[0],w,j,base,candidates[j],q.systems,q.re,q.re_lo,q.re_hi,q.p,q.holm_family])
  common=A[0].index.intersection(A[1].index);B=(A[0].loc[common]+A[1].loc[common])/2
  F,p,df1,df2=hotelling(B);shape.append([dataset+'_matched',y,len(B),F,p,df1,df2])
  for v,val in enumerate(B.mean().values):
   se=B.iloc[:,v].std(ddof=1)/np.sqrt(len(B));ci=t.ppf(.975,len(B)-1)*se
   curves.append([dataset+'_matched',y,v,len(B),val,val-ci,val+ci])
  for term in sorted(set(gs[0].term)&set(gs[1].term)):
   q=[g[g.term==term].set_index('site').beta for g in gs];common=q[0].index.intersection(q[1].index);v=(q[0].loc[common]+q[1].loc[common])/2;n=len(v)
   if n<5:continue
   se=v.std(ddof=1)/np.sqrt(n);ci=t.ppf(.975,n-1)*se
   match.append([dataset,'sum',y,term,n,v.mean(),v.mean()-ci,v.mean()+ci,2*t.sf(abs(v.mean()/se),n-1),int(((q[0].loc[common]>0)&(q[1].loc[common]>0)).sum())])
# Timing contrast: common systems, average wave estimates.
gs=[d[(d.db==w)&d['mode'].eq('timing')&d.outcome.eq('social')] for w in ['PISA2022','PISA2025']]
for term in sorted(set(gs[0].term)&set(gs[1].term)):
 q=[g[g.term==term].set_index('site').beta for g in gs];c=q[0].index.intersection(q[1].index);v=(q[0].loc[c]+q[1].loc[c])/2;n=len(v)
 if n<5:continue
 se=v.std(ddof=1)/np.sqrt(n);ci=t.ppf(.975,n-1)*se
 match.append(['PISA','timing','social',term,n,v.mean(),v.mean()-ci,v.mean()+ci,2*t.sf(abs(v.mean()/se),n-1),int(((q[0].loc[c]>0)&(q[1].loc[c]>0)).sum())])
pd.DataFrame(discover,columns='dataset outcome discovery_wave test_wave selected_knot linear_sse piecewise_sse systems re lo hi p holm_family'.split()).to_csv(O/'selected_knot.csv',index=False,float_format='%.10g')
pd.DataFrame(shape,columns='db outcome systems F p df1 df2'.split()).to_csv(O/'omnibus_nonlinearity.csv',index=False,float_format='%.10g')
pd.DataFrame(curves,columns='db outcome ordinal_frequency systems gap lo hi'.split()).to_csv(O/'equal_system_curves.csv',index=False,float_format='%.10g')
pd.DataFrame(match,columns='dataset mode outcome term systems beta lo hi p both_positive'.split()).to_csv(O/'matched_systems.csv',index=False,float_format='%.10g')
print(pd.DataFrame(discover,columns='dataset outcome discovery_wave test_wave selected_knot linear_sse piecewise_sse systems re lo hi p holm_family'.split()).to_string(index=False))
