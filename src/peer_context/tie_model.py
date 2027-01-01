"""Exploratory tie proportion conditional on peer mean and midrank."""
import sys,numpy as np,pandas as pd
import analyze as a
for db in sys.argv[1:]:
 d=a.read(db);ys=[k for k in ['life','lonely','belong','belong_item','support'] if k in d];out=[]
 for site,g in d.groupby('site',sort=True):
  full=g.dropna(subset=['site','cluster','x','w']);full=full[full.w>0].copy()
  if len(full)<250:continue
  sw=full.groupby('cluster').w.transform('sum');tw=full.groupby(['cluster','x']).w.transform('sum')
  tie=(tw-full.w)/(sw-full.w);h=a.contexts(g,'main',14 if db.startswith('PISA') else 9)
  h['tie']=tie.reindex(h.index);h['midrank']=h['rank']+.5*h['tie']
  for y in ys:
   q=h.dropna(subset=[y,'x','age','male','ses','peer','midrank','tie','peer_ses','peer_male','w'])
   if len(q)<250:continue
   w=q.w.to_numpy(float);w=w/w.mean();peer=q.peer.to_numpy(float);cen=peer-np.average(peer,weights=w)
   ctrl=np.column_stack([np.ones(len(q)),pd.get_dummies(q.x.astype(int),drop_first=True,dtype=float),q.age,q.male,q.ses,q.peer_ses,q.peer_male]);X=np.column_stack([ctrl,cen,q.midrank*10,q.tie*10])
   r=a.fit(q[y].to_numpy(float),X,w,q.cluster.astype(str).to_numpy())
   if r is None:continue
   b,V,G=r;out.append([db,site,'midrank_tie',y,'M4','tie_10pp',len(q),G,b[-1],np.sqrt(max(0,V[-1,-1])),int((q.x<=1).sum())])
 r=pd.DataFrame(out,columns='db site mode outcome model term n clusters beta se nlow'.split());a.synth(r).to_csv(a.OUT/f'{db}_tie_summary.csv',index=False);print(db,len(r),flush=True)
