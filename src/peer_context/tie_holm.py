"""Exploratory Holm correction for the separate post-hoc tie model family."""
import pandas as pd,numpy as np
from scipy.stats import t
from pathlib import Path
p=Path('results/peer_context')
z=pd.concat([pd.read_csv(f) for f in sorted(p.glob('*_tie_summary.csv'))],ignore_index=True)
z['p']=2*t.sf(abs(z.re/((z.re_hi-z.re_lo)/2/t.ppf(.975,z.systems-1))),z.systems-1)
j=z.p.sort_values();z.loc[j.index,'holm']=np.minimum(1,np.maximum.accumulate(j.values*np.arange(len(j),0,-1)))
z.to_csv(p/'tie_holm.csv',index=False)
