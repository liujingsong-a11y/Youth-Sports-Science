from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
P=Path(__file__).resolve().parents[2];O=P/'results/pisa2025'
d=pd.concat([pd.read_csv(O/f'domain_systems_{y}.csv') for y in [2022,2025]])
assert np.isfinite(d.b).all()
rows=[];rng=np.random.default_rng(263)
for (m,k),g in d.groupby(['model','outcome']):
 q=g.pivot(index='system',columns='year',values='b').dropna();n=len(q)
 if n<3:continue
 for yr,x in [(2022,q[2022]),(2025,q[2025]),('change',q[2025]-q[2022])]:
  a=g[(g.year==yr)&g.system.isin(q.index)];b=x.mean();hw=t.ppf(.975,n-1)*x.sem();loo=(x.sum()-x)/(n-1)
  boot=np.quantile(rng.choice(x.to_numpy(),(5000,n)).mean(1),[.025,.975])
  rows.append([m,k,yr,n,a.n.sum(),a.frequent.sum(),b,b-hw,b+hw,2*t.sf(abs(b/x.sem()),n-1),int((x>0).sum()),int((q>0).all(axis=1).sum()),q[2022].corr(q[2025]),loo.min(),loo.max(),*boot])
r=pd.DataFrame(rows,columns='model outcome year systems n frequent b lo hi p positive positive_both r loo_min loo_max boot_lo boot_hi'.split())
for tag,mask in [('all',r.year!='change'),('change',r.year=='change')]:
 p=r[mask].p.sort_values();r.loc[p.index,'holm']=np.minimum(1,np.maximum.accumulate(p.values*np.arange(len(p),0,-1)))
r.to_csv(O/'domain_summary.csv',index=False)
print(r[((r.model=='main')|(r.outcome=='life_minus_belong')|((r.model=='items')&r.outcome.isin(['positive','negative','positive_minus_negative','life_minus_omit_lonely'])))].round(5).to_string(index=False))
