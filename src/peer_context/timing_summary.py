from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import t
p=Path('results/dose_asymmetry')
d=pd.concat([pd.read_csv(f) for f in sorted(p.glob('PISA*_timing.csv'))],ignore_index=True)
df=d.systems-1;se=(d.re_hi-d.re_lo)/(2*t.ppf(.975,df));d['p']=2*t.sf(abs(d.re/se),df)
i=d.term=='shift_after';v=d.loc[i,'p'].to_numpy();o=np.argsort(v);h=np.empty(len(v));h[o]=np.minimum(1,np.maximum.accumulate((len(v)-np.arange(len(v)))*v[o]));d.loc[i,'p_holm_all14']=h
d.to_csv(p/'timing_combined.csv',index=False)
print(d[i][['db','mode','outcome','n','re','re_lo','re_hi','p_holm_all14']].round(5).to_string(index=False))
a=pd.read_csv(p/'PISA2022_timing_site.csv');b=pd.read_csv(p/'PISA2025_timing_site.csv')
def core(x):return x[(x['mode']=='main')&(x.outcome=='belong')&(x.term=='shift_after')][['site','beta']]
x=core(a).merge(core(b),on='site',suffixes=('_22','_25'));print('matched systems',len(x),'positive both',((x.beta_22>0)&(x.beta_25>0)).sum())
