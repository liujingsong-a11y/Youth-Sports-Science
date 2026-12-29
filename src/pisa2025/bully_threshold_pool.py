from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import t
O=Path(__file__).resolve().parents[2]/'results/pisa2025'
d=pd.concat([pd.read_csv(O/f'bully_threshold_{y}.csv') for y in [2022,2025]])
rows=[]
for (m,k),g in d.groupby(['model','term']):
 q=g.pivot(index='system',columns='year',values='interaction').dropna()
 for year,x in q.items():
  n=len(x);b=x.mean();h=t.ppf(.975,n-1)*x.sem()
  rows.append([m,k,year,n,g[(g.year==year)&g.system.isin(q.index)].n.sum(),b,b-h,b+h,int((x>0).sum()),2*t.sf(abs(b/x.sem()),n-1),int((q>0).all(axis=1).sum())])
r=pd.DataFrame(rows,columns='model term year systems n mean lo hi positive p positive_both'.split())
p=r.p.sort_values();r.loc[p.index,'holm_all_posthoc']=np.minimum(1,np.maximum.accumulate(p.values*np.arange(len(p),0,-1)))
print(r.round(5).to_string(index=False));r.to_csv(O/'bully_threshold_summary.csv',index=False)
