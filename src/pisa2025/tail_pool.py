from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import t
O=Path(__file__).resolve().parents[2]/'results/pisa2025'
def combine(name):return pd.concat([pd.read_csv(O/f'tail_{name}_{yr}.csv') for yr in [2022,2025]])
d=combine('estimates');df=combine('distributions')
a=df.groupby(['year','victim','sport']).agg(n=('n','sum'),low=('low','mean'),ceiling=('ceiling','mean'),mean=('mean','mean'))
print(a);a.to_csv(O/'tail_descriptive.csv')
rows=[];rng=np.random.default_rng(20261229)
for (m,o),g in d.groupby(['model','outcome']):
 q=g.pivot(index='system',columns='year',values='interaction');assert q.shape==(48,2) and q.notna().all().all()
 for yr,f in g.groupby('year'):
  x=f.interaction;n=len(x);avg=x.mean();hw=t.ppf(.975,n-1)*x.sem();loo=(x.sum()-x)/(n-1)
  boot=np.quantile(rng.choice(x.to_numpy(),(5000,n)).mean(1),[.025,.975])
  rows.append([m,o,yr,n,f.n.sum(),f.less.mean(),f.frequent.mean(),avg,avg-hw,avg+hw,2*t.sf(abs(avg/x.sem()),n-1),int((x<0).sum()),int((q<0).all(axis=1).sum()),loo.min(),loo.max(),*boot])
r=pd.DataFrame(rows,columns='model outcome year systems n less frequent effect lo hi p negative both_negative loo_min loo_max boot_lo boot_hi'.split())
p=r.p.sort_values();r.loc[p.index,'holm90']=np.minimum(1,np.maximum.accumulate(p.to_numpy()*np.arange(len(p),0,-1)))
r.to_csv(O/'tail_summary.csv',index=False)
print(r[(r.model=='main')|r.outcome.isin(['le4','logPR'])].round(5).to_string(index=False))
