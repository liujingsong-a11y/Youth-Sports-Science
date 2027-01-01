"""Aggregate-only multiplicity, exact BRR and cluster comparison."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
p=Path('results/timing_brr')
def pval(d):
 df=d.systems-1;se=(d.re_hi-d.re_lo)/(2*t.ppf(.975,df));return 2*t.sf(abs(d.re/se),df)
def holm(p):
 p=np.asarray(p);i=np.argsort(p);r=np.empty(len(p));r[i]=np.minimum(1,np.maximum.accumulate((len(p)-np.arange(len(p)))*p[i]));return r
d=pd.concat([pd.read_csv(f) for f in sorted(p.glob('PISA*_summary.csv'))],ignore_index=True);d['p']=pval(d);d['p_holm']=np.nan
for i in [(d.model=='timing_brr')&(d.term=='shift_after'),(d.model=='timing_brr')&(d.term=='sex_difference'),
          (d.model=='timing_cluster')&(d.term=='shift_after')&((d['mode']=='social')|~d.outcome.eq('belong'))]:
 if i.any():d.loc[i,'p_holm']=holm(d.loc[i,'p'])
d.to_csv(p/'brr_combined.csv',index=False)
print(d[(d.term=='shift_after') & ((d.model=='timing_brr')|(d['mode']=='social')|~d.outcome.eq('belong'))][['db','mode','outcome','model','systems','n','re','re_lo','re_hi','positive','p_holm']].round(5).to_string(index=False))
files=sorted(p.glob('PISA*_specificity.csv'))
if files:
 s=pd.concat([pd.read_csv(f) for f in files],ignore_index=True);s['p']=pval(s);s['p_holm']=np.nan
 for i in [(s['mode']=='exact_heterogeneity')&(s.term=='ses_interaction'),
          (s['mode']=='exact_heterogeneity')&(s.term=='sex_difference'),
          (s['mode']=='items')&s.outcome.str.startswith('item')&(s.term=='shift_after'),
          (s['mode']=='items')&s.outcome.isin(['positive','negative_absence','positive_minus_negative'])&(s.term=='shift_after'),
          s['mode'].str.startswith('total_')&(s.term=='shift_after')]:
  if i.any():s.loc[i,'p_holm']=holm(s.loc[i,'p'])
 s.to_csv(p/'specificity_combined.csv',index=False)
 print(s[((s['mode']=='exact_heterogeneity')&s.term.isin(['shift_after','ses_interaction','sex_difference']))|((s['mode']=='items')&(s.term=='shift_after'))|(s['mode'].str.startswith('total_')&(s.term=='shift_after'))][['db','mode','outcome','term','systems','n','re','re_lo','re_hi','p_holm']].round(5).to_string(index=False))
