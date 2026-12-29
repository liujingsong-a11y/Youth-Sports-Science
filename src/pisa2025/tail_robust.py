"""After tail_fit.py for both cycles. REML and modified Hartung-Knapp, approximate prediction intervals."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t,binomtest,trim_mean
from scipy.optimize import minimize_scalar
O=Path(__file__).resolve().parents[2]/'results/pisa2025'
d=pd.concat([pd.read_csv(O/f'tail_estimates_{y}.csv') for y in (2022,2025)])
rows=[]
for k in ['le4','shortfall5','life']:
 a=d[(d.model=='main')&(d.outcome==k)]
 b=a.pivot(index='system',columns='year',values='interaction').dropna()
 print(k,'corr',b.corr().iloc[0,1])
 diff=b[2025]-b[2022];print('change',diff.mean(),t.interval(.95,len(diff)-1,loc=diff.mean(),scale=diff.sem()))
 for y,g in a.groupby('year'):
  x=g.interaction.values;v=g.se.values**2;n=len(x);assert n==48 and min(v)>0
  def f(u):
   w=1/(v+u);m=np.average(x,weights=w)
   return np.log(v+u).sum()+np.log(w.sum())+w@((x-m)**2)
  u=minimize_scalar(f,bounds=(0,2),method='bounded',options={'xatol':1e-14}).x
  if f(0)<f(u):u=0
  w=1/(v+u);m=np.average(x,weights=w);se=np.sqrt(max(1,w@((x-m)**2)/(n-1))/w.sum())
  h=t.ppf(.975,n-1)*se;p=t.ppf(.975,n-2)*np.sqrt(u+se**2)
  rows.append([k,y,m,m-h,m+h,m-p,m+p,u**.5,np.median(x),trim_mean(x,.1),np.average(x,weights=g.n),binomtest(int(sum(x<0)),n).pvalue, np.sort(x)[5:].mean(),np.sort(x)[:-5].mean()])
r=pd.DataFrame(rows,columns='outcome year re lo hi pi_lo pi_hi tau median trimmed size_weighted sign_p drop_low5 drop_high5'.split());print(r.round(6).to_string(index=False));r.to_csv(O/'tail_robust.csv',index=False)
