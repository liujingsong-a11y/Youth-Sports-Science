from pathlib import Path
import sys,numpy as np,pandas as pd
P=Path(__file__).resolve().parents[2];O=P/'results/pisa2025';yr=sys.argv[1]
d=pd.read_pickle(P/'data/raw'/('pisa'+yr)/'bully.pkl')
W=['W_FSTUWT']+[f'W_FSTURWT{i}' for i in range(1,81)]
B='ST038Q04NA ST038Q05NA ST038Q07NA ST038Q08NA'.split()
S=['ST294Q05JA','ST295Q05JA']
C=['ST004D01T','AGE','GRADE','ESCS']
d['life']=d.ST016Q01NA.where(d.ST016Q01NA.between(0,10))
d['lonely']=(d.ST034Q06TA<=2).astype(float).where(d.ST034Q06TA.between(1,4))
d['sport']=d[S].sum(axis=1)-2;d['bul']=d[B].max(axis=1)
ok=d[S].isin(range(1,7)).all(axis=1)&d[B].isin(range(1,5)).all(axis=1)&d.ST004D01T.isin([1,2])&d[C+['CNTSCHID']].notna().all(axis=1)&(d[W[0]]>0)&d[W].ge(0).all(axis=1)
d['ok']=ok
rows=[];audit=[]
def fit(g,model,ys):
 if len(g)<500:return
 x=g.sport.to_numpy(float)/2
 if model=='any':x=(x>0).astype(float)
 v=(g.bul.to_numpy()>=(4 if model=='weekly' else 3)).astype(float)
 if min(v.sum(),len(v)-v.sum())<80:return
 if model=='any' and np.bincount((2*v+x).astype(int),minlength=4).min()<20:return
 h=pd.factorize(g.CNTSCHID)[0]
 z=g[C].to_numpy(float);z-=z.mean(0)
 mat=np.column_stack([x,x*v,v,z])
 if model=='strata':
  h=pd.factorize(2*h+v)[0];mat=np.column_stack([x,x*v,z,z*v[:,None],z*x[:,None]])
 Y=g[ys].to_numpy(float);A=np.ascontiguousarray(np.column_stack([mat,Y]).T);k=mat.shape[1];est=[]
 for w in g[W].to_numpy(float).T:
  w=np.ascontiguousarray(w);den=np.maximum(np.bincount(h,weights=w),1e-12)
  AX=A[:k]*w;H=np.array([np.bincount(h,weights=j) for j in AX])
  cross=AX@A.T-(H/den)@np.vstack([H,*[np.bincount(h,weights=j*w) for j in A[k:]]]).T
  b,_,rank,_=np.linalg.lstsq(cross[:,:k],cross[:,k:],rcond=1e-10)
  if rank<k:
   null=np.linalg.svd(cross[:,:k])[2][rank:]
   if np.max(abs(null[:,:2]))>1e-6:print('excluded',c,model,flush=True);return
   if not est:print('redundant control',c,model,rank,k,flush=True)
  est.append([b[0],b[0]+b[1],b[1]])
 est=np.array(est);se=np.sqrt(.05*((est[1:]-est[0])**2).sum(0))
 for j,y in enumerate(ys):rows.append([yr,c,model,y,len(g),int(v.sum()),g.CNTSCHID.nunique(),*est[0,:,j],*se[:,j]])
for c,f in d.groupby('CNT'):
 a=f[f.ok];g=a.dropna(subset=['life','lonely','BELONG'])
 audit.append([c,len(f),len(a),a.life.count(),len(g),int((g.bul>=3).sum())])
 fit(a.dropna(subset=['life']),'life_full',['life'])
 for model in ['main','weekly','any','strata']:fit(g,model,['life','lonely','BELONG'])
 print(c,flush=True)
pd.DataFrame(rows,columns='year system model outcome n victimized schools slope_less slope_frequent interaction se_less se_frequent se_interaction'.split()).to_csv(O/f'bully_estimates_{yr}.csv',index=False)
pd.DataFrame(audit,columns='system raw base life joint frequent_joint'.split()).to_csv(O/f'bully_audit_{yr}.csv',index=False)
