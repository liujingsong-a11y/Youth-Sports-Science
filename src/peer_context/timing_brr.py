"""PISA exact Fay-BRR refits of timing composition (no fixed exposure approximation).
School FE main; strict school x identical uncensored summed frequency FE overlap;
demographics and paid work covariate sensitivity. Raw files local.
"""
import sys
from pathlib import Path
import numpy as np,pandas as pd
import pyreadstat as ps
import analyze as a
OUT=Path('results/timing_brr');OUT.mkdir(parents=True,exist_ok=True)
def load(db):
 p=Path('data/raw/pisa' if db.endswith('2025') else 'data/raw/pisa2022');f=next(p.glob('*.[sS][aA][vV]'))
 _,m=ps.read_sav(f,metadataonly=True)
 mp={'CNT':'site','CNTSCHID':'cluster','AGE':'age','ESCS':'ses','ST004D01T':'sex','ST294Q05JA':'before','ST295Q05JA':'after','ST016Q01NA':'life','ST034Q06TA':'lonely','BELONG':'belong','ST034Q03TA':'belong_item','W_FSTUWT':'w','ST294Q04JA':'work_b','ST295Q04JA':'work_a','IMMIG':'immig','REPEAT':'repeat','GRADE':'grade','FAMSUP':'fam','BULLIED':'bully','FEELSAFE':'safe'}
 if 'MALE' in m.column_names:mp['MALE']='male_alt'
 reps=[f'W_FSTURWT{i}' for i in range(1,81)];assert all(k in m.column_names for k in reps)
 d,_=ps.read_sav(f,usecols=list(mp)+reps);d=d.rename(columns=mp)
 d['male']=a.valid(d.male_alt,0,1) if 'male_alt' in d else a.valid(d.sex,1,2)-1
 for k in ['before','after','work_b','work_a']:d[k]=a.valid(d[k],1,6)-1
 d['total']=d.before+d.after;d['age']=a.valid(d.age,14,17);d['ses']=a.valid(d.ses,-10,10)
 d['immig']=a.valid(d.immig,1,3);d['repeat']=a.valid(d.repeat,0,1);d['grade']=a.valid(d.grade,-5,5)
 for k in ['fam','bully','safe','belong']:d[k]=a.valid(d[k],-10,10)
 d['life']=a.valid(d.life,0,10);d['lonely']=a.valid(d.lonely,1,4).map({1:0.,2:0.,3:1.,4:1.})
 d['belong_item']=a.valid(d.belong_item,1,4).map({1:1.,2:1.,3:0.,4:0.})
 d=d[d.cluster.notna() & ~pd.to_numeric(d.cluster,errors='coerce').isin([0,-1,9999997,9999998,9999999])]
 return d,reps
def raw_design(z,mode):
 m=z.male.to_numpy(float)-.5;age=z.age.to_numpy(float);ses=z.ses.to_numpy(float);aft=z.after.to_numpy(float)
 cat=pd.get_dummies(z.total.astype(int),drop_first=True,dtype=float).to_numpy()
 ctrl=np.column_stack([cat*m[:,None],m,age,ses,age*m,ses*m])
 if mode=='main':ctrl=np.column_stack([cat,ctrl])
 if mode in ['adjusted','social','hetero_adjusted']:
  more=pd.get_dummies(z[['immig','repeat','grade','work_b','work_a']].astype(int).astype(str),drop_first=True,dtype=float).to_numpy()
  ctrl=np.column_stack([ctrl,more])
 if mode=='social':ctrl=np.column_stack([ctrl,z[['fam','bully','safe']].to_numpy(float)])
 if mode.startswith('hetero'):
  # ESCS on OECD's original scale, evaluated at zero; allow SES-specific frequency profile.
  ctrl=np.column_stack([ctrl,cat*ses[:,None],ses*m])
  return np.column_stack([ctrl,aft,aft*m,aft*ses])
 return np.column_stack([ctrl,aft,aft*m])
def fit(g,y,mode,reps,exact_brr):
 need=[y,'before','after','total','male','ses','age','w']+reps
 if mode in ['adjusted','social','hetero_adjusted']:need+=['immig','repeat','grade','work_b','work_a']
 if mode=='social':need+=['fam','bully','safe']
 z=g.dropna(subset=need).copy();z=z[z.w>0]
 z=z[z.groupby('cluster').cluster.transform('size')>=5].copy()
 if len(z)<250:return None
 if mode!='main':
  # exact counts: no 5+ response; same-school, same summed morning/afternoon day-slots
  z=z[(z.before<5)&(z.after<5)].copy()
  if len(z)<250:return None
  z['fe']=pd.factorize(pd.MultiIndex.from_arrays([z.cluster,z.total]))[0]
  gg=z.groupby('fe').after;z=z[gg.transform('nunique')>=2].copy()
 else:z['fe']=pd.factorize(z.cluster)[0]
 if len(z)<250 or z.cluster.nunique()<20:return None
 z=z.sort_values('fe',kind='stable');f=z.fe.to_numpy();starts=np.r_[0,np.flatnonzero(f[1:]!=f[:-1])+1];idx=np.cumsum(np.r_[0,(f[1:]!=f[:-1]).astype(int)])
 X0=raw_design(z,mode);yy=z[y].to_numpy(float);W=z[['w']+reps].to_numpy(float)
 if not np.isfinite(W).all() or (W<0).any():return None
 def dm(A,w,den):
  sums=np.add.reduceat(A*w[:,None],starts,axis=0)
  return A-(sums/den[:,None])[idx]
 # Identify variables that vary within FE at final weights; no outcome-driven removal.
 w0=W[:,0];den0=np.add.reduceat(w0,starts)
 XX=dm(X0,w0,den0);keep=XX.std(axis=0)>1e-10
 nt=3 if mode.startswith('hetero') else 2
 if not keep[-nt:].all():return None
 X0=X0[:,keep];XX=XX[:,keep]
 # Full-rank selection limited to controls; preserve target terms.
 from scipy.linalg import qr
 target=XX[:,-nt:];ctrl=XX[:,:-nt]
 # residualize controls on target before pivoting, guaranteeing target retained
 if np.linalg.matrix_rank(target)<nt:return None
 Q,_=np.linalg.qr(target,mode='reduced');res=ctrl-Q@(Q.T@ctrl)
 if ctrl.shape[1]:
  _,rr,piv=qr(res,mode='economic',pivoting=True)
  rank=int((np.abs(np.diag(rr))>1e-9).sum());inds=np.r_[np.sort(piv[:rank]),np.arange(XX.shape[1]-nt,XX.shape[1])].astype(int)
  X0=X0[:,inds];XX=XX[:,inds]
 scl=y in ['belong','life'];n=len(z);cl=z.cluster.astype(str).to_numpy()
 def calculate(w):
  den=np.add.reduceat(w,starts)
  if np.any(den<=0):return None
  A=dm(X0,w,den);B=yy-(np.add.reduceat(yy*w,starts)/den)[idx]
  if scl:
   mu=np.average(yy,weights=w);sd=np.sqrt(np.average((yy-mu)**2,weights=w))
   if sd<=0:return None
   B=B/sd
  gram=A.T@(w[:,None]*A);rhs=A.T@(w*B)
  try:b=np.linalg.solve(gram,rhs)
  except np.linalg.LinAlgError:return None
  return b,A,B
 final=calculate(w0)
 if final is None:return None
 b,A,B=final;G=z.cluster.nunique()
 # Full final-weight model cluster sandwich as diagnostic comparator
 covfit=a.fit(B,A,w0/w0.mean(),cl)
 if covfit is None:return None
 V=covfit[1];df=n-X0.shape[1]-len(starts)
 if df<=0:return None
 V*= (n-X0.shape[1])/df
 if exact_brr:
  rr=[]
  for j in range(1,81):
   q=calculate(W[:,j])
   if q is None:return None
   rr.append(q[0][-nt:])
  delta=np.asarray(rr)-b[-nt:];VB=delta.T@delta/20.
 else:VB=None
 out=[]
 contrasts={'shift_after':[1.,0.],'sex_difference':[0.,1.],'girls':[1.,-.5],'boys':[1.,.5]}
 if nt==3:
  contrasts={k:v+[0.] for k,v in contrasts.items()};contrasts.update({'ses_interaction':[0.,0.,1.],'low_ses':[1.,0.,-1.],'high_ses':[1.,0.,1.]})
 for term,c in contrasts.items():
  c=np.asarray(c);out.append((term,n,G,float(c@b[-nt:]),float(np.sqrt(max(0,c@V[-nt:,-nt:]@c))),float(np.sqrt(max(0,c@VB@c))) if VB is not None else np.nan,int((z.total<=1).sum()),len(starts)))
 return out
def run(db):
 d,reps=load(db);rows=[];audit=[]
 for site,g in d.groupby('site',sort=True):
  for y,mode,brr in [('belong','main',True),('belong','exact',True),('belong','adjusted',True),('belong','social',False),('belong_item','exact',False),('lonely','exact',False),('life','exact',False)]:
   r=fit(g,y,mode,reps,brr)
   if r is None:continue
   for term,n,G,b,se,sb,nlow,groups in r:
    rows.append([db,site,mode,y,'timing_cluster',term,n,G,b,se,nlow])
    if brr:rows.append([db,site,mode,y,'timing_brr',term,n,G,b,sb,nlow])
   audit.append([db,site,mode,y,n,G,groups,80 if brr else 0])
  print(db,site,len(audit),flush=True)
 r=pd.DataFrame(rows,columns='db site mode outcome model term n clusters beta se nlow'.split())
 r.to_csv(OUT/f'{db}_site.csv',index=False);a.synth(r).to_csv(OUT/f'{db}_summary.csv',index=False)
 pd.DataFrame(audit,columns='db site mode outcome n schools fe_groups replicates'.split()).to_csv(OUT/f'{db}_audit.csv',index=False)
 print(db,'DONE',len(d),len(rows),flush=True)
if __name__=='__main__':
 for db in sys.argv[1:]:run(db)
