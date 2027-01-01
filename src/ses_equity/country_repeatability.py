"""Exploratory cross-wave repeatability of country-specific PA x SES contrasts."""
import numpy as np,pandas as pd
from scipy.stats import pearsonr,spearmanr
from pathlib import Path
I=Path('results/ses_curve');O=Path('results/ses_stratification')
rows=[]
for dataset,dbs in [('PISA',['PISA2022','PISA2025']),('HBSC',['HBSC2018','HBSC2022'])]:
 for outcome in ['social','life']:
  for term in ['high_minus_low','linear_slope','gap_0']:
   x=[]
   for db in dbs:
    d=pd.read_csv(I/f'{db}_site.csv');x.append(d[(d.outcome==outcome)&(d['mode']=='sum')&(d.term==term)].set_index('site')[['beta','se']])
   m=x[0].join(x[1],lsuffix='1',rsuffix='2',how='inner').dropna()
   if len(m)<5:continue
   u,v=m.beta1.to_numpy(),m.beta2.to_numpy();r,p=pearsonr(u,v);rho,ps=spearmanr(u,v)
   rng=np.random.default_rng(20270102);j=rng.integers(0,len(m),size=(5000,len(m)));a=u[j];b=v[j];a-=a.mean(1)[:,None];b-=b.mean(1)[:,None];den=np.sqrt((a*a).sum(1)*(b*b).sum(1));bs=np.divide((a*b).sum(1),den,out=np.full(len(den),np.nan),where=den>0)
   lo,hi=np.nanquantile(bs,[.025,.975])
   # Descriptive moment-based noise correction, assumes independent wave sampling errors.
   v1=np.var(u,ddof=1)-np.mean(m.se1**2);v2=np.var(v,ddof=1)-np.mean(m.se2**2);corr=np.cov(u,v,ddof=1)[0,1]/np.sqrt(v1*v2) if v1>0 and v2>0 else np.nan
   rows.append([dataset,outcome,term,len(m),r,p,lo,hi,rho,ps,v1,v2,corr,int(((u>0)&(v>0)).sum())])
pd.DataFrame(rows,columns='dataset outcome term systems pearson p bootstrap_lo bootstrap_hi spearman spearman_p corrected_var1 corrected_var2 corrected_corr_unbounded both_positive'.split()).to_csv(O/'country_repeatability.csv',index=False,float_format='%.10g')
print(pd.DataFrame(rows,columns='dataset outcome term systems pearson p bootstrap_lo bootstrap_hi spearman spearman_p corrected_var1 corrected_var2 corrected_corr_unbounded both_positive'.split()).to_string(index=False))
