"""Combine item-available and exact BRR heterogeneity separate Holm families."""
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import t
p=Path('results/timing_brr')
def enrich(d):
 df=d.systems-1;se=(d.re_hi-d.re_lo)/(2*t.ppf(.975,df));d['p']=2*t.sf(abs(d.re/se),df);d['p_holm']=np.nan;return d
def holm(v):
 v=np.asarray(v);i=np.argsort(v);r=np.empty(len(v));r[i]=np.minimum(1,np.maximum.accumulate((len(v)-np.arange(len(v)))*v[i]));return r
d=enrich(pd.concat([pd.read_csv(f) for f in sorted(p.glob('PISA*_items_available.csv'))],ignore_index=True))
i=d.term=='shift_after';d.loc[i,'p_holm']=holm(d.loc[i,'p']);d.to_csv(p/'items_combined.csv',index=False)
print(d[i][['db','outcome','n','re','re_lo','re_hi','p_holm']].round(5).to_string(index=False))
fs=sorted(p.glob('PISA*_hetero.csv'))
if fs:
 h=enrich(pd.concat([pd.read_csv(f) for f in fs],ignore_index=True))
 for term in ['shift_after','ses_interaction','sex_difference']:
  i=h.term==term;h.loc[i,'p_holm']=holm(h.loc[i,'p'])
 h.to_csv(p/'hetero_combined.csv',index=False)
 print(h[h.term.isin(['shift_after','ses_interaction','sex_difference','high_ses','low_ses'])][['db','mode','term','systems','n','re','re_lo','re_hi','p_holm']].round(5).to_string(index=False))
