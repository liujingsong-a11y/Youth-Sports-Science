"""Independent check via explicit weighted centering for a subset of main estimates."""
import numpy as np,pandas as pd
from pathlib import Path
P=Path(__file__).resolve().parents[2];O=P/'results/pisa2025'
rows=[]
for yr in [2022,2025]:
 d=pd.read_pickle(P/f'data/raw/pisa{yr}/bully.pkl')
 r=pd.read_csv(O/f'bully_estimates_{yr}.csv');r=r[(r.model=='main')&(r.outcome=='life')].sort_values('system')
 for z in r.iloc[::9].itertuples():
  a=d[d.CNT==z.system].dropna().copy()
  assert len(a)==z.n,(z.system,len(a),z.n)
  a['sport']=(a.ST294Q05JA+a.ST295Q05JA-2)/2
  a['v']=(a.filter(regex='^ST038').max(axis=1)>=3).astype(float)
  a['iv']=a.v*a.sport
  x=a[['sport','v','iv','ST004D01T','AGE','GRADE','ESCS','ST016Q01NA']]
  vals=[]
  for w in ['W_FSTUWT']+[f'W_FSTURWT{i}' for i in range(1,81)]:
   h=a.CNTSCHID;ww=a[w];u=x.mul(ww,axis=0).groupby(h).transform('sum').div(ww.groupby(h).transform('sum'),axis=0)
   f=(x-u).mul(np.sqrt(ww),axis=0).to_numpy()
   vals.append(np.linalg.lstsq(f[:,:-1],f[:,-1],rcond=None)[0][2])
  se=np.sqrt(.05*np.sum((np.array(vals[1:])-vals[0])**2))
  rows.append([yr,z.system,abs(vals[0]-z.interaction),abs(se-z.se_interaction)])
q=pd.DataFrame(rows,columns=['year','system','abs_error','abs_se_error']);print(q);assert q.iloc[:,2:].max().max()<1e-7
q.to_csv(O/'bully_verification.csv',index=False)
