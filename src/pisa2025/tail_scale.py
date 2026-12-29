"""Use the SAME fitted linear probability model for standardized relative and absolute comparisons."""
from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import t
O=Path(__file__).resolve().parents[2]/'results/pisa2025'
rows=[];sums=[]
for yr in (2022,2025):
 d=pd.read_csv(O/f'tail_estimates_{yr}.csv').query("model=='main'")
 e=d.query("outcome=='le4'").set_index('system')
 p=pd.read_pickle(O.parents[1]/f'data/raw/pisa{yr}/bully.pkl')
 a=p['ST294Q05JA']+p['ST295Q05JA'];v=p.filter(regex='^ST038').max(axis=1)
 p=p.dropna();p=p[p.CNT.isin(e.index)].copy()
 p['v']=(v.loc[p.index]>=3).astype(int);p['x']=(a.loc[p.index]>2).astype(int);p['y']=(p.ST016Q01NA<=4).astype(int)
 assert (p.groupby('CNT').size()==e.n.sort_index()).all()
 tab=d.pivot(index='system',columns='outcome',values='interaction')
 for c,g in p.groupby('CNT'):
  r=[]
  for j,h in g.groupby('v'):
   b=e.loc[c,['less','frequent'][j]];p0=np.average(h.y-b*h.x,weights=h.W_FSTUWT);r.extend([p0,p0+b])
  assert min(r)>0 and max(r)<1
  b=tab.loc[c];rows.append([yr,c,*r,np.log(r[1]/r[0]),np.log(r[3]/r[2]),np.log((r[3]/r[2])/(r[1]/r[0])),-b.shortfall5-b.above5,-b.shortfall5,b.life])
r=pd.DataFrame(rows,columns='year system less_zero less_any frequent_zero frequent_any log_less log_frequent log_ratio lower_minus_upper lower total'.split())
r.to_csv(O/'tail_scale_systems.csv',index=False)
for yr,g in r.groupby('year'):
 for j in r.columns[2:]:
  x=g[j];b=x.mean();hw=t.ppf(.975,len(x)-1)*x.sem();vals=np.array([b,b-hw,b+hw]);vals=np.exp(vals) if j.startswith('log') else vals
  sums.append([yr,j,*vals,2*t.sf(abs(b/x.sem()),len(x)-1) if j in ['log_ratio','lower_minus_upper'] else None])
 print('fraction of average interaction from lower component',yr,g.lower.mean()/g.total.mean())
q=pd.DataFrame(sums,columns=['year','quantity','estimate','lo','hi','nominal_p']);print(q.to_string(index=False));q.to_csv(O/'tail_scale_summary.csv',index=False)
