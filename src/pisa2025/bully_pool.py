import pandas as pd,numpy as np
from pathlib import Path
from scipy.stats import t
O=Path(__file__).resolve().parents[2]/'results/pisa2025'
d=pd.concat([pd.read_csv(O/f'bully_estimates_{y}.csv') for y in (2022,2025)])
assert np.isfinite(d.select_dtypes('number')).all().all()
assert np.allclose(d.slope_frequent-d.slope_less,d.interaction)
rows=[]
for (m,o),g in d.groupby(['model','outcome']):
 q=g.pivot(index='system',columns='year',values='interaction').dropna()
 for yr,z in g.groupby('year'):
  for label,a in [('all',z),('common',z[z.system.isin(q.index)])]:
   x=a.interaction;k=len(x);mu=x.mean();se=x.sem();hw=t.ppf(.975,k-1)*se;loo=(x.sum()-x)/(k-1)
   rows.append([m,o,yr,label,k,a.n.sum(),a.victimized.sum(),a.slope_less.mean(),a.slope_frequent.mean(),mu,mu-hw,mu+hw,2*t.sf(abs(mu/se),k-1),int((x>0).sum()),loo.min(),loo.max(),(q[2022]*q[2025]>0).sum(),q[2022].corr(q[2025])])
r=pd.DataFrame(rows,columns='model outcome year subset systems n frequent slope_less slope_frequent interaction lo hi p positive loo_min loo_max concordant cross_r'.split())
for (yr,label),z in r.groupby(['year','subset']):
 p=z.p.sort_values();r.loc[p.index,'holm']=np.minimum(1,np.maximum.accumulate(p.values*np.arange(len(p),0,-1)))
r.to_csv(O/'bully_summary.csv',index=False)
print(r[r.subset=='common'].round(5).to_string(index=False))
