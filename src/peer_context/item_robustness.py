"""PISA social connectedness scales excluding loneliness and positive/negative items separately."""
import sys
from pathlib import Path
import numpy as np,pandas as pd,pyreadstat as ps
import analyze as a
for db in sys.argv[1:]:
 year=db[-4:];f=next(Path('data/raw/pisa' if year=='2025' else 'data/raw/pisa2022').glob('*.[sS][aA][vV]'))
 cols=['CNT','CNTSCHID','AGE','ESCS','ST004D01T','ST294Q05JA','ST295Q05JA','W_FSTUWT']
 _,meta=ps.read_sav(f,metadataonly=True)
 alt='MALE' in meta.column_names;items=[f'ST034Q0{i}TA' for i in range(1,7)]
 d,_=ps.read_sav(f,usecols=cols+items+(['MALE'] if alt else []));d=d.rename(columns=dict(zip(cols,['site','cluster','age','ses','sex','before','after','w'])))
 d['male']=a.valid(d.MALE,0,1) if alt else a.valid(d.sex,1,2)-1
 d['age']=a.valid(d.age,14,17);d['ses']=a.valid(d.ses,-10,10);d['x']=a.valid(d.before,1,6)+a.valid(d.after,1,6)-2
 d=d[d.cluster.astype(str)!='9999997'].copy()
 for i,c in enumerate(items,1):
  d[c]=a.valid(d[c],1,4)
  if i in [2,3,5]:d[c]=5-d[c]
 d['no_loneliness']=d[items[:5]].mean(axis=1,skipna=False)
 d['positive_connection']=d[[items[i-1] for i in [2,3,5]]].mean(axis=1,skipna=False)
 d['no_outsider_awkward']=d[[items[i-1] for i in [1,4]]].mean(axis=1,skipna=False)
 out=[]
 for site,g in d.groupby('site',sort=True):
  for mode,minn in [('main',14),('split',7)]:
   h=a.contexts(g,mode,minn)
   for y in ['no_loneliness','positive_connection','no_outsider_awkward']:
    q=h.dropna(subset=[y,'x','age','male','ses','peer','rank','peer_ses','peer_male','w'])
    if len(q)<250:continue
    w=q.w.to_numpy(float);w=w/w.mean();peer=q.peer.to_numpy(float);cen=peer-np.average(peer,weights=w)
    ctrl=np.column_stack([np.ones(len(q)),pd.get_dummies(q.x.astype(int),drop_first=True,dtype=float),q.age,q.male,q.ses,q.peer_ses,q.peer_male]);X=np.column_stack([ctrl,cen,q['rank']*10])
    r=a.fit(q[y].to_numpy(float),X,w,q.cluster.astype(str).to_numpy())
    if r is None:continue
    b,V,G=r;out.append([db,site,mode,y,'M3','relative_10pp',len(q),G,b[-1],np.sqrt(max(0,V[-1,-1])),int((q.x<=1).sum())])
 r=pd.DataFrame(out,columns='db site mode outcome model term n clusters beta se nlow'.split());a.synth(r).to_csv(a.OUT/f'{db}_items_summary.csv',index=False);print(db,len(r),flush=True)
