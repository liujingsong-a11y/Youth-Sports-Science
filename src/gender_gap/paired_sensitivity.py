from pathlib import Path
from scipy.stats import t
import pandas as pd
p=Path('results/gender_gap');q=pd.read_csv(p/'hbsc_site.csv');q[['country','year']]=q.site.str.split('_',expand=True)
out=[]
for mode,g in q.groupby('mode'):
 a=g.pivot(index=['country','metric'],columns='year',values='est').dropna().reset_index()
 for k,b in a.groupby('metric'):
  x=b['2022']-b['2018'];h=t.ppf(.975,len(x)-1)*x.sem()
  out.append([mode,k,len(x),x.mean(),x.mean()-h,x.mean()+h,(x>0).sum()])
r=pd.DataFrame(out,columns='mode metric systems change lo hi positive'.split());r.to_csv(p/'hbsc_paired_sensitivity.csv',index=False)
print(r[r.metric.isin(['days','frequency_component','participation_component'])].round(4).to_string(index=False))
