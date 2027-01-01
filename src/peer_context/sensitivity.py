"""Summarize exploratory family-wise multiplicity and sensitivity across model specifications."""
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import t
p=Path('results/peer_context')
files=[p/f'{k}_summary.csv' for k in ['HBSC2018','HBSC2022','PISA2022','PISA2025'] if (p/f'{k}_summary.csv').exists()]
z=pd.concat([pd.read_csv(f) for f in files])
z=z[((z.model=='M1')&(z.term=='peer'))|((z.model=='M2')&(z.term.isin(['interaction_low','peer_low'])))|((z.model=='M3')&(z.term=='relative_10pp'))].copy()
z['p_re']=2*t.sf(abs(z.re/((z.re_hi-z.re_lo)/2/t.ppf(.975,z.systems-1))),z.systems-1)
z['holm_main']=np.nan
# one family across all main outcomes, terms, and survey waves; sensitivity runs not counted as independent evidence
j=z[z['mode']=='main'].sort_values('p_re')
z=z.reset_index(drop=True);j=z[z['mode']=='main'].sort_values('p_re')
z.loc[j.index,'holm_main']=np.minimum(1,np.maximum.accumulate(j.p_re.to_numpy()*np.arange(len(j),0,-1)))
z.to_csv(p/'all_sensitivity.csv',index=False)
print(z[z['mode']=='main'][['db','outcome','term','systems','n','re','re_lo','re_hi','holm_main']].round(4).to_string(index=False))
