"""Country-code matched HBSC 2018/2022 contrast; repeated cross-sections, not individual change."""
from pathlib import Path
import pandas as pd
from scipy.stats import t
p=Path('results/gender_gap')
q=pd.read_csv(p/'hbsc_site.csv');q=q[q['mode']=='main'].copy();q[['country','year']]=q.site.str.split('_',expand=True)
r=q.pivot(index=['country','metric'],columns='year',values='est').dropna().reset_index();r['diff']=r['2022']-r['2018']
out=[]
for k,g in r.groupby('metric'):
 x=g['diff'];h=t.ppf(.975,len(x)-1)*x.sem();loo=(x.sum()-x)/(len(x)-1)
 out.append([k,len(x),x.mean(),x.mean()-h,x.mean()+h,(x>0).sum(),loo.min(),loo.max()])
pd.DataFrame(out,columns='metric systems change lo hi positive loo_min loo_max'.split()).to_csv(p/'hbsc_paired.csv',index=False)
