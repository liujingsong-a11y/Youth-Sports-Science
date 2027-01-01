"""Synthesis, multiplicity accounting and matched-system replication diagnostics."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
O=Path('results/ses_equity');dbs=['HBSC2018','HBSC2022','PISA2022','PISA2025']
d=pd.concat([pd.read_csv(O/f'{db}_summary.csv') for db in dbs],ignore_index=True)
# Main PISA BRR; alternate and context cluster-sandwich only. Do not double count variance methods.
is_pisa=d.db.str.startswith('PISA');d=d[~(is_pisa&d['mode'].eq('main')&d.method.eq('cluster'))].copy()
def holm(p):
 p=np.asarray(p);o=np.argsort(p);v=np.empty(len(p));v[o]=np.minimum(1,np.maximum.accumulate(p[o]*np.arange(len(p),0,-1)));return v
d['holm_family']=np.nan
for mode,term in [('main','gap_change'),('alternate_cut','gap_change'),('context','triple')]:
 ix=d['mode'].eq(mode)&d.term.eq(term);d.loc[ix,'holm_family']=holm(d.loc[ix,'p'])
d['holm_social_only']=np.nan
for mode,term in [('main','gap_change'),('alternate_cut','gap_change'),('context','triple')]:
 ix=d['mode'].eq(mode)&d.term.eq(term)&d.outcome.eq('social');d.loc[ix,'holm_social_only']=holm(d.loc[ix,'p'])
d.to_csv(O/'combined_summary.csv',index=False)
r=[]
for dataset in ['HBSC','PISA']:
 yrs=[x for x in dbs if x.startswith(dataset)]
 p=[pd.read_csv(O/f'{y}_site.csv') for y in yrs]
 for m,term in [('main','gap_change'),('alternate_cut','gap_change'),('context','triple')]:
  for y in sorted(set(p[0].outcome)&set(p[1].outcome)):
   meth='BRR' if dataset=='PISA' and m=='main' else 'cluster'
   q=[v[(v['mode']==m)&(v.outcome==y)&(v.term==term)&(v.method==meth)] for v in p]
   z=q[0].merge(q[1],on='site');v=(z.beta_x+z.beta_y)/2;n=len(v)
   if n<5:continue
   se=v.std(ddof=1)/np.sqrt(n);h=t.ppf(.975,n-1)*se
   r.append([dataset,m,y,term,meth,n,v.mean(),v.mean()-h,v.mean()+h,2*t.sf(abs(v.mean()/se),n-1),int(((z.beta_x>0)&(z.beta_y>0)).sum()),z.beta_x.corr(z.beta_y)])
pd.DataFrame(r,columns='dataset mode outcome term method matched_sites equal lo hi p both_positive correlation'.split()).to_csv(O/'matched_systems.csv',index=False)
print(d[(d['mode']=='main')&(d.term=='gap_change')][['db','outcome','systems','n','re','re_lo','re_hi','p','holm_family','holm_social_only']].to_string(index=False))
