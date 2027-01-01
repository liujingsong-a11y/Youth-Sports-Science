"""Exploratory cross-sectional school/cluster context models; no causal interpretation.
Run at repo root. Weighted per-system regressions, cluster sandwich, random-effects synthesis.
"""
from pathlib import Path
import sys,zipfile
import numpy as np,pandas as pd
from scipy.stats import t
from scipy.optimize import minimize_scalar
import pyreadstat as ps
OUT=Path('results/peer_context');OUT.mkdir(parents=True,exist_ok=True)
def valid(x,lo,hi):return x.where(x.between(lo,hi))
def read(db,rep=False):
 if db.startswith('PISA'):
  year=db[-4:];f=next(Path('data/raw/pisa' if year=='2025' else 'data/raw/pisa2022').glob('*.[sS][aA][vV]'))
  _,m=ps.read_sav(f,metadataonly=True)
  cols=['CNT','CNTSCHID','AGE','ESCS','ST004D01T','ST294Q05JA','ST295Q05JA','ST016Q01NA','ST034Q06TA','BELONG','ST034Q03TA','W_FSTUWT']
  if 'MALE' in m.column_names:cols+=['MALE']
  print(db, 'metadata',m.number_rows,[(k,m.column_names_to_labels.get(k)) for k in cols[5:11]],flush=True)
  d,_=ps.read_sav(f,usecols=cols+([k for k in m.column_names if k.startswith('W_FSTURWT')] if rep else []))
  d=d.rename(columns=dict(zip(cols,['site','cluster','age','ses','sex','before','after','life','lonely','belong','belong_item','w','male_alt'])))
  if 'male_alt' in d:d['male']=valid(d.male_alt,0,1)
  else:d['male']=valid(d.sex,1,2)-1
  d['x']=valid(d.before,1,6)+valid(d.after,1,6)-2
  d['life']=valid(d.life,0,10)
  d['lonely']=valid(d.lonely,1,4).map({1:1.,2:1.,3:0.,4:0.})
  d['belong']=valid(d.belong,-10,10)
  d['belong_item']=valid(d.belong_item,1,4).map({1:1.,2:1.,3:0.,4:0.})
  d['age']=valid(d.age,14,17);d['ses']=valid(d.ses,-10,10)
  d=d[d.cluster.astype(str)!='9999997']
 else:
  year=db[-4:];z=zipfile.ZipFile('raw/Allrounds_CSV.zip');f=next(k for k in z.namelist() if k.startswith('HBSC'+year) and k.endswith('.csv'))
  cols=['countryno','cluster','weight','sex','agecat','IRRELFAS_LMH','physact60','lifesat','studaccept','studtogether','studhelpful','lonely']
  d=pd.read_csv(z.open(f),sep=';',encoding_errors='replace',usecols=lambda c:c in cols,dtype=str)
  d=d.apply(lambda s:pd.to_numeric(s.str.replace(',','.',regex=False),errors='coerce'))
  d=d.rename(columns={'countryno':'site','weight':'w','agecat':'age','IRRELFAS_LMH':'ses','physact60':'x','lifesat':'life'})
  d['male']=2-valid(d.sex,1,2);d['x']=valid(d.x,0,7);d['age']=valid(d.age,1,3);d['ses']=valid(d.ses,1,3);d['life']=valid(d.life,0,10)
  # Classmate support proxy, not a validated school-belonging index.
  d['support']=6-d[['studaccept','studtogether','studhelpful']].where(d[['studaccept','studtogether','studhelpful']].apply(lambda s:s.between(1,5))).mean(axis=1,skipna=False)
  if 'lonely' in d:d['lonely']=valid(d.lonely,1,5).map({1:0.,2:0.,3:0.,4:1.,5:1.})
 return d
def contexts(g,mode,min_n):
 # Exposure peers are defined before outcome/covariate selection.
 g=g.dropna(subset=['site','cluster','x','w']);g=g[g.w>0].copy()
 group=pd.factorize(g.cluster)[0];n=len(g);w=g.w.to_numpy(float);x=g.x.to_numpy(int)
 # For a split-sample sensitivity use other half of same cluster; no same-person exposure.
 split=(mode=='split')
 half=np.random.default_rng(20270101).integers(0,2,n) if split else np.zeros(n,int)
 a=2*group+half if split else group; b=2*group+1-half if split else group
 size=int(max(a.max(),b.max()))+1 if n else 0
 if not n:return g.assign(peer=np.nan,rank=np.nan,peer_ses=np.nan,peer_male=np.nan,peern=0)
 def aggregate(v,weights=w,leave=True):
  v=np.asarray(v,float);ok=np.isfinite(v);wv=np.where(ok,weights,0)
  den=np.bincount(a,weights=wv,minlength=size)[b];num=np.bincount(a,weights=np.where(ok,v,0)*wv,minlength=size)[b]
  if not split and leave:den-=wv;num-=np.where(ok,v,0)*wv
  return np.divide(num,den,out=np.full(n,np.nan),where=den>0)
 if mode=='unweighted':w=np.ones(n)
 cnt=np.bincount(a,minlength=size)[b]-(0 if split else 1)
 g['peer']=aggregate(x,w);g['peer_ses']=aggregate(g.ses,w);g['peer_male']=aggregate(g.male,w)
 # Strictly greater frequency excludes ties and self; same-group weighted empirical distribution
 bins=int(x.max())+1;tab=np.bincount(a*bins+x,weights=w,minlength=size*bins).reshape(size,bins)
 den=tab.sum(1)[b]-(0 if split else w)
 above=(tab[:,::-1].cumsum(1)[:,::-1]-tab)[b,x]
 g['rank']=np.divide(above,den,out=np.full(n,np.nan),where=den>0);g['peern']=cnt
 return g[g.peern>=min_n]
def fit(y,X,w,cl):
 # HC1 cluster sandwich for weighted regression; student final weights; no PISA BRR re-estimation.
 n,k=X.shape;u,ix=np.unique(cl,return_inverse=True);G=len(u)
 if G<20 or n<250:return
 if np.linalg.matrix_rank(X)<k:return
 A=(X.T*w)@X;inv=np.linalg.pinv(A);beta=inv@(X.T@(w*y));e=y-X@beta
 score=np.zeros((G,k));np.add.at(score,ix,X*(w*e)[:,None])
 V=inv@(score.T@score)@inv*G/(G-1)*(n-1)/(n-k)
 return beta,V,G
def run(db):
 d=read(db);out=[];aud=[]
 ys=['life','lonely','belong','belong_item'] if db.startswith('PISA') else ['life','lonely','support']
 ys=[y for y in ys if y in d]
 for site,g in d.groupby('site',sort=True):
  for mode,minn in [('main',14 if db.startswith('PISA') else 9),('large',24 if db.startswith('PISA') else 19),('split',7 if db.startswith('PISA') else 5),('unweighted',14 if db.startswith('PISA') else 9)]:
   h=contexts(g,mode,minn)
   if len(h)<250:continue
   for y in ys:
    q=h.dropna(subset=[y,'x','age','male','ses','peer','rank','peer_ses','peer_male','w']).copy()
    if len(q)<250:continue
    yv=q[y].to_numpy(float);w=q.w.to_numpy(float);w=w/w.mean();cl=q.cluster.astype(str).to_numpy()
    # categorical own activity to avoid imposed linearity; rank fraction per 10 pp
    x=q.x.to_numpy(int);peer=q.peer.to_numpy(float);rank=q['rank'].to_numpy(float)*10
    low=(x<=1).astype(float);cen=peer-np.average(peer,weights=w)
    dummy=pd.get_dummies(q.x.astype(int),drop_first=True,dtype=float).to_numpy()
    ctrl=np.column_stack([np.ones(len(q)),dummy,q.age,q.male,q.ses,q.peer_ses,q.peer_male])
    base=ctrl.shape[1]
    for model,X in [('M1',np.column_stack([ctrl,cen])),('M2',np.column_stack([ctrl,cen,cen*low])),('M3',np.column_stack([ctrl,cen,rank]))]:
     est=fit(yv,X,w,cl)
     if est is None:continue
     b,V,G=est
     contrasts={'peer':np.eye(len(b))[base]}
     if model=='M2':
      contrasts['interaction_low']=np.eye(len(b))[base+1];contrasts['peer_low']=contrasts['peer']+contrasts['interaction_low']
     if model=='M3':contrasts['relative_10pp']=np.eye(len(b))[base+1]
     for k,c in contrasts.items():
      out.append([db,site,mode,y,model,k,len(q),G,c@b,np.sqrt(max(0,c@V@c)),int(low.sum())])
    aud.append([db,site,mode,y,len(g),len(q),len(np.unique(cl)),int(low.sum())])
 r=pd.DataFrame(out,columns='db site mode outcome model term n clusters beta se nlow'.split())
 r.to_csv(OUT/f'{db}_site.csv',index=False)
 pd.DataFrame(aud,columns='db site mode outcome raw n clusters nlow'.split()).to_csv(OUT/f'{db}_audit.csv',index=False)
 return r
def synth(r):
 out=[]
 for key,g in r.groupby(['db','mode','outcome','model','term']):
  g=g[np.isfinite(g.beta)&np.isfinite(g.se)];n=len(g)
  if n<5:continue
  x=g.beta.to_numpy();v=np.maximum(g.se.to_numpy()**2,1e-10);q=t.ppf(.975,n-1);mu=x.mean();h=q*x.std(ddof=1)/np.sqrt(n)
  def fun(tau2):
   w=1/(v+tau2);b=np.dot(w,x)/w.sum()
   return .5*(np.log(v+tau2).sum()+np.log(w.sum())+np.dot(w,(x-b)**2))
  tau2=minimize_scalar(fun,bounds=(0,max(1e-8,10*x.var()+v.max())),method='bounded',options={'xatol':1e-12}).x
  w=1/(v+tau2);re=np.dot(w,x)/w.sum();rh=q*np.sqrt(max(1,np.dot(w,(x-re)**2)/(n-1))/w.sum())
  loo=(x.sum()-x)/(n-1)
  out.append([*key,n,g.n.sum(),g.clusters.sum(),g.nlow.sum(),mu,mu-h,mu+h,re,re-rh,re+rh,np.sqrt(tau2),(x>0).sum(),loo.min(),loo.max()])
 return pd.DataFrame(out,columns='db mode outcome model term systems n clusters nlow equal lo hi re re_lo re_hi tau positive loo_min loo_max'.split())
if __name__=='__main__':
 for db in sys.argv[1:]:
  r=run(db);synth(r).to_csv(OUT/f'{db}_summary.csv',index=False)
  print(db,'done',len(r),flush=True)
