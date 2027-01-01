"""Aggregate-only school/individual timing interaction multiplicity."""
import numpy as np,pandas as pd
from pathlib import Path
from scipy.stats import t
p=Path('results/timing_climate')
def holm(v):
 v=np.asarray(v);i=np.argsort(v);out=np.empty(len(v));out[i]=np.minimum(1,np.maximum.accumulate((len(v)-np.arange(len(v)))*v[i]));return out
def enrich(d):
 df=d.systems-1;se=(d.re_hi-d.re_lo)/(2*t.ppf(.975,df));d['p']=2*t.sf(abs(d.re/se),df);d['p_holm']=np.nan;return d
fs=sorted(p.glob('PISA*_summary.csv'))
if fs:
 d=enrich(pd.concat([pd.read_csv(f) for f in fs],ignore_index=True))
 for i in [(d.model=='climate_brr')&(d['mode']=='20270104_base'),(d.model=='climate_brr')&(d['mode']!='20270104_base'),(d.model=='climate_cluster')&~d.outcome.eq('belong')]:
  if i.any():d.loc[i,'p_holm']=holm(d.loc[i,'p'])
 d.to_csv(p/'school_combined.csv',index=False)
 print(d[(d.model=='climate_brr')|((d.model=='climate_cluster')&~d.outcome.eq('belong'))][['db','mode','outcome','model','term','systems','n','re','re_lo','re_hi','p_holm']].round(5).to_string(index=False))
fs=sorted(p.glob('PISA*_personal.csv'))
if fs:
 d=enrich(pd.concat([pd.read_csv(f) for f in fs],ignore_index=True))
 for i in [(d.model=='individual_brr')&(d['mode']=='base'),(d.model=='individual_brr')&(d['mode']=='adjusted'),(d.model=='individual_cluster')&~d.outcome.eq('belong')]:
  if i.any():d.loc[i,'p_holm']=holm(d.loc[i,'p'])
 d.to_csv(p/'personal_combined.csv',index=False)
 print(d[(d.model=='individual_brr')|((d.model=='individual_cluster')&~d.outcome.eq('belong'))][['db','mode','outcome','model','term','systems','n','re','re_lo','re_hi','p_holm']].round(5).to_string(index=False))
fs=sorted(p.glob('PISA*_domain.csv'))
if fs:
 d=enrich(pd.concat([pd.read_csv(f) for f in fs],ignore_index=True))
 i=d.term.eq('difference');d.loc[i,'p_holm']=holm(d.loc[i,'p'])
 d.to_csv(p/'domain_combined.csv',index=False)
 print(d[['db','mode','term','systems','n','re','re_lo','re_hi','p_holm']].round(5).to_string(index=False))
