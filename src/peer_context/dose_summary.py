"""Aggregate, calculate Holm families and exploratory equivalence tests."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
p=Path('results/dose_asymmetry')
d=pd.concat([pd.read_csv(f) for f in sorted(p.glob('*_summary.csv')) if f.name!='combined_summary.csv'],ignore_index=True)
def holm(p):
 p=np.asarray(p);i=np.argsort(p);r=np.empty(len(p));r[i]=np.minimum(1,np.maximum.accumulate((len(p)-np.arange(len(p)))*p[i]));return r
df=d.systems-1;se=(d.re_hi-d.re_lo)/(2*t.ppf(.975,df));d['p']=2*t.sf(abs(d.re/se),df)
soc=d.outcome.isin(['support','belong']);main=soc&(d.model=='sum')&(d['mode']=='fe')
d['p_holm_primary']=np.nan;d['p_holm_sensitivity']=np.nan;d['p_tost_margin']=np.nan;d['p_holm_tost']=np.nan
for term in ['asymmetry','low_gain','high_gain','sex_difference','interior_asymmetry']:
 i=main&(d.term==term)
 d.loc[i,'p_holm_primary']=holm(d.loc[i,'p'])
i=soc&d.term.isin(['asymmetry','interior_asymmetry','relative_asymmetry'])&~(main&(d.term=='asymmetry'))
d.loc[i,'p_holm_sensitivity']=holm(d.loc[i,'p'])
# 0.05 within-system SD per two-category contrast: exploratory small-effect margin, not a clinical MCID.
i=main&(d.term=='high_gain')
d.loc[i,'p_tost_margin']=np.maximum(t.sf((d.loc[i,'re']+.05)/se[i],df[i]),t.cdf((d.loc[i,'re']-.05)/se[i],df[i]))
d.loc[i,'p_holm_tost']=holm(d.loc[i,'p_tost_margin'])
# Binary favorable tail comparison correction, separate family.
i=(d.outcome=='social_ok')&(d.model=='sum')&(d['mode']=='fe')&(d.term=='asymmetry')
d.loc[i,'p_holm_primary']=holm(d.loc[i,'p'])
d.to_csv(p/'combined_summary.csv',index=False)
print(d[main&d.term.isin(['low_gain','high_gain','asymmetry','interior_asymmetry','sex_difference'])][['db','term','systems','n','re','re_lo','re_hi','p_holm_primary','p_holm_tost','p_holm_sensitivity']].round(5).to_string(index=False))
