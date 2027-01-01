"""PISA BRR sensitivity: first-order replicate score variance conditional on fixed peer exposures.
This is not a full design-consistent variance of the generated peer covariates.
"""
import sys
import numpy as np,pandas as pd
import analyze as a
for db in sys.argv[1:]:
 d=a.read(db,rep=True);reps=[k for k in d if k.startswith('W_FSTURWT')];assert len(reps)==80
 out=[]
 for site,g in d.groupby('site',sort=True):
  h=a.contexts(g,'main',14)
  for y in ['life','lonely','belong','belong_item']:
   q=h.dropna(subset=[y,'x','age','male','ses','peer','rank','peer_ses','peer_male','w']+reps)
   if len(q)<250:continue
   w=q.w.to_numpy(float);R=q[reps].to_numpy(float)
   if not np.isfinite(R).all() or (R<0).any():continue
   x=q.x.to_numpy(int);low=(x<=1).astype(float);peer=q.peer.to_numpy(float);cen=peer-np.average(peer,weights=w)
   ctrl=np.column_stack([np.ones(len(q)),pd.get_dummies(q.x.astype(int),drop_first=True,dtype=float),q.age,q.male,q.ses,q.peer_ses,q.peer_male]);base=ctrl.shape[1];yv=q[y].to_numpy(float)
   for model,X in [('M1',np.column_stack([ctrl,cen])),('M2',np.column_stack([ctrl,cen,cen*low])),('M3',np.column_stack([ctrl,cen,q['rank']*10]))]:
    if np.linalg.matrix_rank(X)<X.shape[1] or q.cluster.nunique()<20:continue
    inv=np.linalg.pinv((X.T*w)@X);b=inv@(X.T@(w*yv));e=yv-X@b
    # Fay BRR f=.5, 80 replicates; first-order Taylor, fixed generated exposures.
    delta=(R.T@(X*e[:,None]))@inv
    terms={'peer':np.eye(len(b))[base]}
    if model=='M2':terms.update({'interaction_low':np.eye(len(b))[base+1],'peer_low':np.eye(len(b))[base]+np.eye(len(b))[base+1]})
    if model=='M3':terms['relative_10pp']=np.eye(len(b))[base+1]
    for k,c in terms.items():out.append([db,site,'brr_fixed',y,model,k,len(q),q.cluster.nunique(),c@b,np.sqrt(np.sum((delta@c)**2)/20),int(low.sum())])
 r=pd.DataFrame(out,columns='db site mode outcome model term n clusters beta se nlow'.split());a.synth(r).to_csv(a.OUT/f'{db}_brr_summary.csv',index=False)
 print(db,len(r),flush=True)
