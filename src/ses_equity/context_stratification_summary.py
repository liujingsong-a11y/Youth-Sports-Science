from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
O=Path('results/ses_stratification')
dbs=['HBSC2018','HBSC2022','PISA2022','PISA2025']
d=pd.concat([pd.read_csv(O/f'{x}_site.csv') for x in dbs])
r=pd.concat([pd.read_csv(O/f'{x}_summary.csv') for x in dbs],ignore_index=True)
def holm(p):
 p=np.asarray(p);i=np.argsort(p);z=np.empty(len(p));z[i]=np.minimum(1,np.maximum.accumulate(p[i]*np.arange(len(p),0,-1)));return z
core=['peer_mean_gap_at_mean','peer_mean_triple','peer_strat_gap_at_mean','peer_strat_triple','rank_gap']
r['holm_primary']=np.nan
r['holm_all_terms']=np.nan
for _,g in r.groupby(['db','mode','outcome']):
 ix=g.index[g.term.isin(core)];r.loc[ix,'holm_primary']=holm(r.loc[ix,'p'])
 r.loc[g.index,'holm_all_terms']=holm(g.p)
r.to_csv(O/'combined_summary.csv',index=False,float_format='%.10g')
for db,g in r.groupby('db'):g.to_csv(O/f'{db}_adjusted.csv',index=False,float_format='%.10g')
rows=[]
for dataset in ['HBSC','PISA']:
 for outcome in ['social','life']:
  for mode in ['main','alternate']:
   for term in core+['peer_ses_gap_at_mean','peer_ses_triple']:
    g=d[(d.db.str.startswith(dataset))&(d.outcome.eq(outcome))&(d['mode'].eq(mode))&(d.term.eq(term))]
    if g.empty:continue
    p=g.pivot(index='site',columns='db',values='beta').dropna()
    if p.shape[1]!=2 or len(p)<5:continue
    for contrast,z in [('average',p.mean(axis=1)),('wave2_minus_wave1',p.iloc[:,1]-p.iloc[:,0])]:
     n=len(z);se=z.std(ddof=1)/np.sqrt(n);c=t.ppf(.975,n-1)*se
     rows.append([dataset,outcome,mode,term,contrast,n,z.mean(),z.mean()-c,z.mean()+c,2*t.sf(abs(z.mean()/se),n-1),int((p.gt(0).all(axis=1)).sum())])
pd.DataFrame(rows,columns='dataset outcome mode term contrast systems beta lo hi p both_positive'.split()).to_csv(O/'matched.csv',index=False,float_format='%.10g')
print(r[(r.outcome=='social')&r.term.isin(core)][['db','mode','term','systems','n','re','re_lo','re_hi','p','holm_primary']].to_string(index=False))
