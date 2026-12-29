# Exploratory post hoc decomposition. Reuse identical main-model data cleaning.
from pathlib import Path
import sys,numpy as np,pandas as pd
P=Path(__file__).resolve().parents[2];O=P/'results/pisa2025'
exec((Path(__file__).with_name('bully_fit.py')).read_text().split('def fit(')[0])
from scipy.stats import t
for c,base in d[d.ok].dropna(subset=['life']).groupby('CNT'):
 f=base.dropna(subset=['lonely','BELONG'])
 if len(base)<500:continue
 for typ in ['joint','strict','weekly','categorical','any_strict','any_weekly','any_full']:
  if typ=='any_full':f=base
  if len(f)<500:continue
  v=(f.bul.to_numpy()>=(4 if typ in ['weekly','any_weekly'] else 3)).astype(float)
  s=f.sport.to_numpy(float);a=(s>0).astype(float);b=(s-a)/2
  if np.bincount((2*v+a).astype(int),minlength=4).min()<20:continue
  h=pd.factorize(f.CNTSCHID)[0];z=f[C].to_numpy(float);z-=z.mean(0)
  X=np.column_stack([a,b,a*v,b*v,v,z])
  if typ=='strict':
   h=pd.factorize(h*2+v)[0];X=np.column_stack([a,b,a*v,b*v,z,z*v[:,None],z*a[:,None],z*b[:,None]])
  if typ.startswith('any_'):
   X=np.column_stack([a,a*v,v,z])
   if typ=='any_strict':
    h=pd.factorize(h*2+v)[0];X=np.column_stack([a,a*v,z,z*v[:,None],z*a[:,None]])
  if typ=='categorical':
   bins=np.column_stack([(s>=1)&(s<=2),(s>=3)&(s<=5),(s>=6)]).astype(float)
   X=np.column_stack([bins,bins*v[:,None],v,z])
  w=f.W_FSTUWT.to_numpy();Y=f.life.to_numpy()
  def dm(j):return j-(np.bincount(h,weights=j*w)/np.bincount(h,weights=w))[h]
  X=np.stack([dm(j) for j in X.T],1);sw=np.sqrt(w)
  beta=np.linalg.lstsq(X*sw[:,None],dm(Y)*sw,rcond=1e-9)[0]
  if typ.startswith('any_'):
   rows.append([yr,c,typ,'any_vs_zero',len(f),beta[1]]);continue
  for name,k in ([('1-2',3),('3-5',4),('6-10',5)] if typ=='categorical' else [('first_vs_zero',2),('per_two_more',3)]):
   rows.append([yr,c,typ,name,len(f),beta[k]])
pd.DataFrame(rows,columns=['year','system','model','term','n','interaction']).to_csv(O/f'bully_threshold_{yr}.csv',index=False)
