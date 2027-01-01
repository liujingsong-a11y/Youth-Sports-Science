"""Build aggregate-only table and Holm-adjusted exploratory multiplicity checks."""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import t
def holm(p):
    p=np.asarray(p); i=np.argsort(p); a=np.empty(len(p)); a[i]=np.minimum(1,np.maximum.accumulate((len(p)-np.arange(len(p)))*p[i])); return a
p=Path('results/peer_similarity')
d=pd.concat([pd.read_csv(f) for f in sorted(p.glob('*_summary.csv')) if f.name!='combined_summary.csv'],ignore_index=True)
d.to_csv(p/'combined_summary.csv',index=False)
q=d[(d['mode']=='split') & d.outcome.isin(['support','belong'])].copy()
df=q.systems-1
se=(q.re_hi-q.re_lo)/(2*t.ppf(.975,df))
q['p_mHK']=2*t.sf(abs(q.re/se),df)
q['p_holm_all']=holm(q.p_mHK)
q['p_holm_primary']=np.nan
m=q.model.isin(['tie','near','distance'])
q.loc[m,'p_holm_primary']=holm(q.loc[m,'p_mHK'])
q.to_csv(p/'social_core.csv',index=False)
print(q[['db','model','n','re','re_lo','re_hi','p_holm_all','p_holm_primary']].round(5).to_string(index=False))
