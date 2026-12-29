from pathlib import Path
import sys,numpy as np,pandas as pd
P=Path(__file__).resolve().parents[2];O=P/'results/pisa2025';yr=sys.argv[1]
d=pd.read_pickle(P/'data/raw'/('pisa'+yr)/'bully.pkl')
W=['W_FSTUWT']+[f'W_FSTURWT{i}' for i in range(1,81)]
B='ST038Q04NA ST038Q05NA ST038Q07NA ST038Q08NA'.split()
S=['ST294Q05JA','ST295Q05JA'];C=['ST004D01T','AGE','GRADE','ESCS']
d['life']=d.ST016Q01NA.where(d.ST016Q01NA.between(0,10))
d['sport']=d[S].sum(axis=1)-2;d['bul']=d[B].max(axis=1)
ok=d[S].isin(range(1,7)).all(axis=1)&d[B].isin(range(1,5)).all(axis=1)&d.ST004D01T.isin([1,2])&d[C+['CNTSCHID','life','BELONG']].notna().all(axis=1)&d.ST034Q06TA.between(1,4)&(d[W[0]]>0)&d[W].ge(0).all(axis=1)
def original(y):return pd.read_csv(O/f'bully_estimates_{y}.csv').query("model=='any' and outcome=='life'").set_index('system')
old=original(yr);panel=old.index.intersection(original(2025 if yr=='2022' else 2022).index)
rows=[];desc=[];checks=[]
def poisson(X,h,w,y):
 # Profile out school intercept by matching weighted event totals within schools
 tot=np.bincount(h,weights=w*y);b=np.zeros(X.shape[1])
 for _ in range(60):
  eta=X@b;mu=w*np.exp(np.clip(eta,-35,35));mu*=(tot/np.bincount(h,weights=mu))[h]
  s=X.T@(w*y-mu);M=X.T*mu
  H=np.array([np.bincount(h,weights=j) for j in M])
  G=M@X-(H/np.maximum(tot,1e-15))@H.T
  inv=np.linalg.pinv(G,rcond=1e-10);step=inv@s
  if np.max(abs(step))<1e-8:
   assert abs((inv@G)[1,1]-1)<1e-6
   return np.array([b[0],b[0]+b[1],b[1]])
  b+=step/max(1,np.max(abs(X@step))/2)
 raise ValueError(c)
for c,g in d[ok&d.CNT.isin(panel)].groupby('CNT'):
 assert len(g)==old.loc[c,'n']
 a=(g.sport.to_numpy()>0).astype(float);y=g.life.to_numpy();assert (y==np.floor(y)).all()
 z=g[C].to_numpy(float);z-=z.mean(0);w0=g.W_FSTUWT.to_numpy()
 for mod in ['main','strict','weekly']:
  v=(g.bul.to_numpy()>=(4 if mod=='weekly' else 3)).astype(float)
  h=pd.factorize(g.CNTSCHID)[0];X=np.column_stack([a,a*v,v,z])
  if mod=='strict':
   h=pd.factorize(2*h+v)[0];X=np.column_stack([a,a*v,z,z*a[:,None],z*v[:,None]])
  if mod=='main':
   for vi in (0,1):
    for ai in (0,1):
     mask=(v==vi)&(a==ai);f=np.bincount(y[mask].astype(int),weights=w0[mask],minlength=11);f/=f.sum()
     desc.append([yr,c,vi,ai,mask.sum(),f[:5].sum(),f[-1],f@np.arange(11),*f])
  indicators=(y[:,None]<=np.arange(10)).astype(float)
  Y=np.column_stack([indicators,y,np.minimum(y,8),np.maximum(5-y,0),np.maximum(y-5,0)])
  vals=[]
  for w in g[W if mod=='main' else W[:1]].to_numpy(float).T:
   den=np.maximum(np.bincount(h,weights=w),1e-12)
   Xd=X-np.array([np.bincount(h,weights=j*w)/den for j in X.T]).T[h]
   cross=Xd.T*w;G=cross@Xd;inv=np.linalg.pinv(G,rcond=1e-10)
   assert abs((inv@G)[1,1]-1)<1e-6
   b=(inv[:2]@cross)@Y
   vals.append([b[0],b[0]+b[1],b[1]])
  vals=np.array(vals);assert np.allclose(-vals[:,:,:10].sum(2),vals[:,:,10])
  se=np.sqrt(.05*((vals[1:]-vals[0])**2).sum(0)) if mod=='main' else np.full_like(vals[0],np.nan)
  if mod=='main':
   checks.append([yr,c,abs(vals[0,2,10]-old.loc[c,'interaction']),abs(se[2,10]-old.loc[c,'se_interaction'])])
  for j,k in enumerate(['le'+str(i) for i in range(10)]+['life','cap8','shortfall5','above5']):
   rows.append([yr,c,mod,k,len(g),*vals[0,:,j],se[2,j]])
  rr=poisson(X,h,w0,(y<=4).astype(float))
  rows.append([yr,c,mod,'logPR',len(g),*rr,np.nan])
 print(c,flush=True)
pd.DataFrame(rows,columns='year system model outcome n less frequent interaction se'.split()).to_csv(O/f'tail_estimates_{yr}.csv',index=False)
pd.DataFrame(desc,columns='year system victim sport n low ceiling mean'.split()+['p'+str(i) for i in range(11)]).to_csv(O/f'tail_distributions_{yr}.csv',index=False)
r=pd.DataFrame(checks,columns='year system error se_error'.split());assert r.iloc[:,2:].max().max()<1e-7
r.to_csv(O/f'tail_checks_{yr}.csv',index=False)
