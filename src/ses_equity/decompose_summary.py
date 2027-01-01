"""Summarize signed decomposition using common equal-system weights (additivity preserved)."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
O=Path('results/ses_decomp')
DB=['HBSC2018','HBSC2022','PISA2022','PISA2025']
terms=['total','distribution','conditional','low_activity_gap','differential_association','equalize_to_high_remaining','equalize_to_low_remaining','participation_high_gap','high_activity_gap','interaction','differential_minus_distribution']
d=pd.concat([pd.read_csv(O/f'{db}_site.csv') for db in DB],ignore_index=True)
r=pd.concat([pd.read_csv(O/f'{db}_summary.csv') for db in DB],ignore_index=True)
def holm(p):
 p=np.asarray(p);o=np.argsort(p);q=np.empty(len(p));q[o]=np.minimum(1,np.maximum.accumulate(p[o]*np.arange(len(p),0,-1)));return q
r['holm_main_social_all_terms']=np.nan
ix=r['mode'].eq('main')&r.outcome.eq('social')
r.loc[ix,'holm_main_social_all_terms']=holm(r.loc[ix,'p'])
r.to_csv(O/'combined_summary.csv',index=False,float_format='%.10g')
def summarize(frame,key):
 n=len(frame)
 if n<5:return None
 q=t.ppf(.975,n-1);m=frame.mean();se=frame.std(ddof=1)/np.sqrt(n);lo=m-q*se;hi=m+q*se
 assert np.isclose(m.total,m.distribution+m.conditional,atol=1e-8)
 assert np.isclose(m.conditional,m.low_activity_gap+m.differential_association,atol=1e-8)
 # Ratio of average signed components, not average country percentage; non-causal.
 rng=np.random.default_rng(20270102)
 a=frame[['total','distribution','conditional','low_activity_gap','differential_association']].to_numpy()
 b=a[rng.integers(n,size=(10000,n))].mean(axis=1)
 rat=np.divide(b[:,1:],b[:,0,None],out=np.full(b[:,1:].shape,np.nan),where=b[:,0,None]>0)
 vals=[]
 for term in frame.columns:
  vals.append(dict(**key,term=term,systems=n,mean=m[term],lo=lo[term],hi=hi[term],p=2*t.sf(abs(m[term]/se[term]),n-1) if se[term]>0 else np.nan))
 ratios=[]
 for j,term in enumerate(['distribution','conditional','low_activity_gap','differential_association']):
  ratios.append(dict(**key,term=term,systems=n,share=m[term]/m.total,lo=np.nanquantile(rat[:,j],.025),hi=np.nanquantile(rat[:,j],.975)))
 return vals,ratios
rows=[];shares=[]
def add(f,key):
 z=summarize(f,key)
 if z:rows.extend(z[0]);shares.extend(z[1])
for (db,mode,y),g in d.groupby(['db','mode','outcome']):
 f=g.pivot(index='site',columns='term',values='beta')[terms].dropna()
 f['conditional_minus_distribution']=f.conditional-f.distribution
 add(f,dict(db=db,mode=mode,outcome=y,comparison='all'))
for ds in ['HBSC','PISA']:
 for (mode,y),g in d[d.db.str.startswith(ds)].groupby(['mode','outcome']):
  v=[h.pivot(index='site',columns='term',values='beta')[terms].dropna() for _,h in g.groupby('db')]
  if len(v)!=2:continue
  common=v[0].index.intersection(v[1].index);f=(v[0].loc[common]+v[1].loc[common])/2
  f['conditional_minus_distribution']=f.conditional-f.distribution
  add(f,dict(db=ds,mode=mode,outcome=y,comparison='matched_two_wave'))
pd.DataFrame(rows).to_csv(O/'equal_system_decomposition.csv',index=False,float_format='%.10g')
pd.DataFrame(shares).to_csv(O/'component_shares.csv',index=False,float_format='%.10g')
# Main social estimates by system, compact aggregate for audit.
d[(d['mode']=='main')&(d.outcome=='social')].to_csv(O/'main_social_systems.csv',index=False,float_format='%.9g')
print(pd.DataFrame(shares).query("mode=='main' and outcome=='social'").to_string(index=False))
