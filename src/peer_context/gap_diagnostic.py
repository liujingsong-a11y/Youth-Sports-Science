"""Matched-sample model ladder: isolate sensitivity to group FE and composition controls."""
import sys
import numpy as np,pandas as pd
from gap_environment import contexts,OUT
from extended_similarity import historical,demean
import analyze as a
for db in sys.argv[1:]:
 old=db in ['HBSC2006','HBSC2014'];d=historical(db) if old else a.read(db);y='belong' if db.startswith('PISA') else 'support';rows=[]
 for site,g in d.groupby('site',sort=True):
  if old:g=g[g.groupby('cluster').cluster.transform('size')<=250]
  h=contexts(g,db,20270102)
  if len(h)<250:continue
  z=h.dropna(subset=[y,'age','male','ses','peer','high','sd','pses','pmale','w'])
  if len(z)<250:continue
  low=(z.x<=1).to_numpy(float);m=z.male.to_numpy(float)-.5;w=z.w.to_numpy(float);w=w/w.mean()
  cat=pd.get_dummies(z.x.astype(int),drop_first=True,dtype=float).to_numpy();u=z.halfgroup.to_numpy();cl=z.cluster.astype(str).to_numpy();yy=z[y].to_numpy(float)
  if min(low.sum(),len(low)-low.sum())<30:continue
  def ctr(col):
   v=z[col].to_numpy(float,copy=True);return v-np.average(v,weights=w)
  age,ses,peer,ps,pm,sd=[ctr(k) for k in ['age','ses','peer','pses','pmale','sd']]
  basic=np.column_stack([cat,m,age,ses])
  full=np.column_stack([cat,cat*m[:,None],m,age,ses,age*m,ses*m,low*age,low*ses,low*ps,low*pm,low*sd,m*ps,m*pm,m*sd,low*m*ps,low*m*pm,low*m*sd])
  for tag,X,fe in [('pooled_basic',np.column_stack([np.ones(len(z)),basic,ps,pm,peer,peer*low]),False),
                  ('within_basic',np.column_stack([basic,peer*low]),True),
                  ('within_full',np.column_stack([full,peer*m,peer*low*m,peer*low]),True)]:
   v=yy
   if fe:X=demean(X,w,u);v=demean(v,w,u)
   keep=np.std(X,axis=0)>1e-9
   if not fe:keep[0]=True
   if not keep[-1]:continue
   r=a.fit(v,X[:,keep],w,cl)
   if r is None:continue
   b,V,G=r;rows.append([db,site,'seed20270102',y,tag,'gap',len(z),G,b[-1],np.sqrt(max(0,V[-1,-1])),int(low.sum())])
 r=pd.DataFrame(rows,columns='db site mode outcome model term n clusters beta se nlow'.split())
 a.synth(r).to_csv(OUT/f'{db}_ladder.csv',index=False);print(db,len(r),flush=True)
