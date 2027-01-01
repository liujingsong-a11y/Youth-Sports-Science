"""Aggregate-only result and multiplicity audit."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
p=Path('results/peer_gap')
d=pd.concat([pd.read_csv(f) for f in sorted(p.glob('*_summary.csv')) if f.name!='combined_summary.csv'],ignore_index=True)
def holm(p):
 p=np.asarray(p);i=np.argsort(p);r=np.empty(len(p));r[i]=np.minimum(1,np.maximum.accumulate((len(p)-np.arange(len(p)))*p[i]));return r
df=d.systems-1;se=(d.re_hi-d.re_lo)/(2*t.ppf(.975,df));d['p']=2*t.sf(abs(d.re/se),df)
# Families: six-wave primary social gap, sex interaction separately, robustness broad family (all social gap variants incl seed)
social=d.outcome.isin(['support','belong']);primary=social&(d['mode']=='seed20270102')&(d.model=='main')
d['p_holm_primary']=np.nan;d['p_holm_social_variants']=np.nan
for term in ['gap','sex_difference']:
 a=primary&(d.term==term);d.loc[a,'p_holm_primary']=holm(d.loc[a,'p'])
 a=social&(d.term==term);d.loc[a,'p_holm_social_variants']=holm(d.loc[a,'p'])
d.to_csv(p/'combined_summary.csv',index=False)
print(d[social&d.term.isin(['gap','sex_difference'])][['db','mode','model','term','systems','n','re','re_lo','re_hi','p_holm_primary','p_holm_social_variants']].round(5).to_string(index=False))
