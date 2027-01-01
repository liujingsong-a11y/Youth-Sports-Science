"""Alternative low-activity cut points, with equal country and RE summary."""
import sys
import numpy as np,pandas as pd
import analyze as a
for db in sys.argv[1:]:
 d=a.read(db);ys=[k for k in ['life','lonely','belong','belong_item','support'] if k in d];out=[]
 for site,g in d.groupby('site',sort=True):
  h=a.contexts(g,'main',14 if db.startswith('PISA') else 9)
  for y in ys:
   q=h.dropna(subset=[y,'x','age','male','ses','peer','rank','peer_ses','peer_male','w'])
   if len(q)<250:continue
   x=q.x.to_numpy(int);w=q.w.to_numpy(float);w=w/w.mean();peer=q.peer.to_numpy(float);cen=peer-np.average(peer,weights=w)
   ctrl=np.column_stack([np.ones(len(q)),pd.get_dummies(q.x.astype(int),drop_first=True,dtype=float),q.age,q.male,q.ses,q.peer_ses,q.peer_male]);base=ctrl.shape[1];yv=q[y].to_numpy(float)
   for cut in [0,2]:
    low=(x<=cut).astype(float)
    if min(low.sum(),len(low)-low.sum())<30:continue
    X=np.column_stack([ctrl,cen,cen*low]);r=a.fit(yv,X,w,q.cluster.astype(str).to_numpy())
    if r is None:continue
    b,V,G=r
    for k,c in {'interaction_low':np.eye(len(b))[base+1],'peer_low':np.eye(len(b))[base]+np.eye(len(b))[base+1]}.items():
     out.append([db,site,'low_le_'+str(cut),y,'M2',k,len(q),G,c@b,np.sqrt(max(0,c@V@c)),int(low.sum())])
 r=pd.DataFrame(out,columns='db site mode outcome model term n clusters beta se nlow'.split());a.synth(r).to_csv(a.OUT/f'{db}_threshold_summary.csv',index=False);print(db,len(r),flush=True)
