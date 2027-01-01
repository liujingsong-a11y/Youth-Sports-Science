"""Exact timing contrast from PISA system estimates; t intervals across systems."""
from pathlib import Path
import pandas as pd
from scipy.stats import t
p=Path('results/gender_gap');q=pd.read_csv(p/'pisa_site.csv')
out=[]
for mode,g in q.groupby('mode'):
 a=g.pivot(index='site',columns='metric',values='est')
 if not {'before','after','slots'}.issubset(a):continue
 assert ((a.before+a.after-a.slots).abs()<1e-8).all()
 for metric,x in [('after_minus_before',a.after-a.before),('after_share_ratio_of_means',None)]:
  if x is None:
   out.append([mode,metric,len(a),a.after.mean()/a.slots.mean(),None,None,None]);continue
  h=t.ppf(.975,len(x)-1)*x.sem();out.append([mode,metric,len(x),x.mean(),x.mean()-h,x.mean()+h,(x>0).sum()])
r=pd.DataFrame(out,columns='mode metric systems est lo hi positive'.split());print(r.round(4).to_string(index=False));r.to_csv(p/'pisa_timing.csv',index=False)
