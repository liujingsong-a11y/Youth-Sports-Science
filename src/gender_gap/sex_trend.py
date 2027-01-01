"""Sex-specific repeated cross-sectional change among matched HBSC systems."""
from pathlib import Path
import pandas as pd
from scipy.stats import t
p=Path('results/gender_gap');q=pd.read_csv(p/'hbsc_site.csv')
q=q[(q['mode']=='main')&q.metric.isin(['days','any','daily','fiveplus'])].copy()
q[['country','year']]=q.site.str.split('_',expand=True)
v=q.pivot(index=['country','year'],columns='metric',values=['male','female'])
for sex in ['male','female']:v[(sex,'positive_days')]=v[(sex,'days')]/v[(sex,'any')]
v=v.reset_index();out=[]
for sex in ['male','female']:
 for metric in ['days','any','daily','fiveplus','positive_days']:
  a=v.pivot(index='country',columns='year',values=(sex,metric)).dropna()
  x=a['2022']-a['2018'];h=t.ppf(.975,len(x)-1)*x.sem()
  out.append([sex,metric,len(x),a['2018'].mean(),a['2022'].mean(),x.mean(),x.mean()-h,x.mean()+h])
r=pd.DataFrame(out,columns='sex metric systems mean2018 mean2022 change lo hi'.split());print(r.round(4).to_string(index=False));r.to_csv(p/'hbsc_sex_trend.csv',index=False)
