"""Cross-fit school climate moderation of equal-frequency timing, full Fay-BRR.
Independent opposite-half context; school x frequency x half FE; no causal claim.
"""
import sys
from pathlib import Path
import numpy as np,pandas as pd,pyreadstat as ps
from scipy.linalg import qr
import analyze as a
OUT=Path('results/timing_climate');OUT.mkdir(parents=True,exist_ok=True)
KEYS=['bully','safe','accept','ses','total','male']
def load(db):
 f=next(Path('data/raw/pisa' if db.endswith('2025') else 'data/raw/pisa2022').glob('*.[sS][aA][vV]'));_,m=ps.read_sav(f,metadataonly=True)
 mp={'CNT':'site','CNTSCHID':'cluster','AGE':'age','ESCS':'ses','ST004D01T':'sex','ST294Q05JA':'before','ST295Q05JA':'after','BELONG':'belong','ST016Q01NA':'life','ST034Q03TA':'belong_item','ST034Q05TA':'accept','BULLIED':'bully','FEELSAFE':'safe','W_FSTUWT':'w','IMMIG':'immig','REPEAT':'repeat','GRADE':'grade','ST294Q04JA':'work_b','ST295Q04JA':'work_a'}
 if 'MALE' in m.column_names:mp['MALE']='male_alt'
 reps=[f'W_FSTURWT{i}' for i in range(1,81)];assert all(k in m.column_names for k in reps)
 d,_=ps.read_sav(f,usecols=list(mp)+reps);d=d.rename(columns=mp)
 d['male']=a.valid(d.male_alt,0,1) if 'male_alt' in d else a.valid(d.sex,1,2)-1
 for k in ['before','after','work_b','work_a']:d[k]=a.valid(d[k],1,6)-1
 d['total']=d.before+d.after;d['age']=a.valid(d.age,14,17);d['ses']=a.valid(d.ses,-10,10)
 for k in ['bully','safe','belong']:d[k]=a.valid(d[k],-10,10)
 d['accept']=5-a.valid(d.accept,1,4);d['life']=a.valid(d.life,0,10);d['belong_item']=a.valid(d.belong_item,1,4).map({1:1.,2:1.,3:0.,4:0.})
 d['immig']=a.valid(d.immig,1,3);d['repeat']=a.valid(d.repeat,0,1);d['grade']=a.valid(d.grade,-5,5)
 d=d[d.cluster.notna() & ~pd.to_numeric(d.cluster,errors='coerce').isin([0,-1,9999997,9999998,9999999])]
 d=d.dropna(subset=['w']+reps);d=d[(d.w>0)&(d[reps]>=0).all(axis=1)].copy()
 return d,reps
def contexts(g,reps,seed,split=True):
 g=g.copy();h=pd.factorize(g.cluster)[0];half=np.random.default_rng(seed).integers(0,2,len(g)) if split else np.zeros(len(g),int)
 own=2*h+half if split else h;opp=2*h+1-half if split else h
 W=g[['w']+reps].to_numpy(float);size=(2 if split else 1)*(h.max()+1);P=np.full((size,81,len(KEYS)),np.nan);counts=np.zeros((size,len(KEYS)),int)
 order=np.argsort(own,kind='stable');grp=own[order];start=np.r_[0,np.flatnonzero(grp[1:]!=grp[:-1])+1];ids=grp[start];WW=W[order]
 for k,name in enumerate(KEYS):
  vals=g[name].to_numpy(float)[order];valid=np.isfinite(vals);v=np.where(valid,vals,0)
  den=np.add.reduceat(WW*valid[:,None],start,axis=0);num=np.add.reduceat(WW*v[:,None],start,axis=0)
  P[ids,:,k]=np.divide(num,den,out=np.full_like(den,np.nan),where=den>0)
  counts[ids,k]=np.add.reduceat(valid.astype(int),start)
 g['ctx_id']=opp;g['ownhalf']=own
 return g[(counts[opp]>= (5 if split else 10)).all(axis=1)].copy(),P
def fit(g,P,y,mode,reps,brr):
 need=[y,'before','after','total','male','ses','age','w']
 if mode=='adjusted':need+=['immig','repeat','grade','work_b','work_a']
 z=g.dropna(subset=need).copy();z=z[(z.before<5)&(z.after<5)]
 if len(z)<250:return
 # Half x original school x exact uncensored sum, overlap in timing required.
 z['fe']=pd.factorize(pd.MultiIndex.from_arrays([z.ownhalf,z.total]))[0];z=z[z.groupby('fe').after.transform('nunique')>=2].copy()
 if len(z)<250 or z.cluster.nunique()<20:return
 z=z.sort_values('fe',kind='stable');f=z.fe.to_numpy();starts=np.r_[0,np.flatnonzero(f[1:]!=f[:-1])+1];idx=np.cumsum(np.r_[0,(f[1:]!=f[:-1]).astype(int)])
 wmat=z[['w']+reps].to_numpy(float);yy=z[y].to_numpy(float);ci=z.ctx_id.to_numpy(int)
 m=z.male.to_numpy(float)-.5;s=z.ses.to_numpy(float);age=z.age.to_numpy(float);aft=z.after.to_numpy(float)
 cat=pd.get_dummies(z.total.astype(int),drop_first=True,dtype=float).to_numpy()
 ctrl=np.column_stack([cat*m[:,None],cat*s[:,None],m,s,age,age*m,s*m,aft*m,aft*s,aft])
 if mode=='adjusted':ctrl=np.column_stack([ctrl,pd.get_dummies(z[['immig','repeat','grade','work_b','work_a']].astype(int).astype(str),drop_first=True,dtype=float).to_numpy()])
 def design(j,w):
  v=P[ci,j,:]
  if not np.isfinite(v).all():return
  mu=np.average(v,axis=0,weights=w);sd=np.sqrt(np.average((v-mu)**2,axis=0,weights=w))
  if (sd<1e-9).any():return
  v=(v-mu)/sd
  # Context interactions: composition confounders as controls, social climate last
  return np.column_stack([ctrl,aft[:,None]*v[:,3:],aft[:,None]*v[:,:3]])
 def dm(A,w,den):
  sums=np.add.reduceat(A*w[:,None],starts,axis=0);return A-(sums/den[:,None])[idx]
 w0=wmat[:,0];X0=design(0,w0)
 if X0 is None:return
 den=np.add.reduceat(w0,starts);XX=dm(X0,w0,den);keep=XX.std(0)>1e-10
 if not keep[-3:].all():return
 X=XX[:,keep];target=X[:,-3:];C=X[:,:-3]
 if np.linalg.matrix_rank(target)<3:return
 Q,_=np.linalg.qr(target,mode='reduced');res=C-Q@(Q.T@C)
 _,rr,piv=qr(res,mode='economic',pivoting=True);rank=int((np.abs(np.diag(rr))>1e-9).sum());sel=np.r_[np.sort(piv[:rank]),np.arange(X.shape[1]-3,X.shape[1])].astype(int)
 scl=y in ['belong','life'];n=len(z);cl=z.cluster.astype(str).to_numpy()
 def calc(j):
  w=wmat[:,j];D=design(j,w)
  if D is None:return
  den=np.add.reduceat(w,starts)
  if np.any(den<=0):return
  A=dm(D[:,keep][:,sel],w,den);B=yy-(np.add.reduceat(yy*w,starts)/den)[idx]
  if scl:
   mu=np.average(yy,weights=w);sd=np.sqrt(np.average((yy-mu)**2,weights=w))
   if sd<=0:return
   B=B/sd
  try:b=np.linalg.solve(A.T@(A*w[:,None]),A.T@(B*w))
  except np.linalg.LinAlgError:return
  return b,A,B
 out=calc(0)
 if out is None:return
 b,A,B=out;r=a.fit(B,A,w0/w0.mean(),cl)
 if r is None:return
 _,V,G=r;df=n-A.shape[1]-len(starts)
 if df<=0:return
 V*= (n-A.shape[1])/df
 vb=None
 if brr:
  R=[]
  for j in range(1,81):
   q=calc(j)
   if q is None:return
   R.append(q[0][-3:])
  delta=np.asarray(R)-b[-3:];vb=delta.T@delta/20
 return [(k,n,G,float(b[-3+i]),float(np.sqrt(max(0,V[-3+i,-3+i]))),float(np.sqrt(max(0,vb[i,i]))) if vb is not None else np.nan,int((z.total<=1).sum()),len(starts)) for i,k in enumerate(KEYS[:3])]
def run(db):
 d,reps=load(db);rows=[];audit=[]
 for site,g in d.groupby('site',sort=True):
  if len(g)<250:continue
  for seed in [20270104,20270105]:
   h,P=contexts(g,reps,seed)
   if len(h)<250:continue
   jobs=[('belong','base',True),('belong','adjusted',True),('life','base',False),('belong_item','base',False)] if seed==20270104 else [('belong','base',True)]
   for y,mode,brr in jobs:
    r=fit(h,P,y,mode,reps,brr)
    if r is None:continue
    for term,n,G,b,se,sb,nlow,ng in r:
     rows.append([db,site,f'{seed}_{mode}',y,'climate_cluster',term,n,G,b,se,nlow])
     if brr:rows.append([db,site,f'{seed}_{mode}',y,'climate_brr',term,n,G,b,sb,nlow])
    audit.append([db,site,seed,mode,y,n,G,ng,80 if brr else 0])
  print(db,site,len(rows),flush=True)
 r=pd.DataFrame(rows,columns='db site mode outcome model term n clusters beta se nlow'.split())
 r.to_csv(OUT/f'{db}_site.csv',index=False);a.synth(r).to_csv(OUT/f'{db}_summary.csv',index=False)
 pd.DataFrame(audit,columns='db site seed mode outcome n schools fe_groups replicates'.split()).to_csv(OUT/f'{db}_audit.csv',index=False)
 print(db,'DONE',len(d),len(rows),flush=True)
if __name__=='__main__':
 for db in sys.argv[1:]:run(db)
