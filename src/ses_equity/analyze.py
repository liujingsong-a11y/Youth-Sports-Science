"""Exploratory physical activity x relative SES gaps, survey-weighted within-cluster comparisons.
Run from root, individual data remain local. PISA exact Fay-BRR for primary models.
"""
import sys,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
from scipy.optimize import minimize_scalar
OUT=Path('results/ses_equity');OUT.mkdir(parents=True,exist_ok=True)
def valid(x,lo,hi):return x.where(x.between(lo,hi))
def load(db):
 if db.startswith('HBSC'):
  z=zipfile.ZipFile('raw/Allrounds_CSV.zip');f=next(k for k in z.namelist() if k.startswith(db) and k.endswith('.csv'))
  cols=['countryno','cluster','weight','sex','agecat','IRRELFAS_LMH','physact60','lifesat','studaccept','studtogether','studhelpful','lonely']
  d=pd.read_csv(z.open(f),sep=';',encoding_errors='replace',usecols=lambda c:c in cols,dtype=str)
  d=d.apply(lambda s:pd.to_numeric(s.str.replace(',','.',regex=False),errors='coerce')).rename(columns={'countryno':'site','weight':'w','agecat':'age','IRRELFAS_LMH':'ses','physact60':'x','lifesat':'life'})
  d['male']=2-valid(d.sex,1,2);d['x']=valid(d.x,0,7);d['age']=valid(d.age,1,3);d['ses']=valid(d.ses,1,3);d['life']=valid(d.life,0,10)
  d['social']=6-d[['studaccept','studtogether','studhelpful']].where(d[['studaccept','studtogether','studhelpful']].apply(lambda s:s.between(1,5))).mean(axis=1,skipna=False)
  if 'lonely' in d:d['notlonely']=valid(d.lonely,1,5).map({1:1.,2:1.,3:1.,4:0.,5:0.})
  return d,[],5
 import pyreadstat as ps
 f=next(Path('data/raw/pisa' if db=='PISA2025' else 'data/raw/pisa2022').glob('*.[sS][aA][vV]'))
 _,m=ps.read_sav(f,metadataonly=True)
 mp={'CNT':'site','CNTSCHID':'cluster','AGE':'age','ESCS':'ses','ST004D01T':'sex','ST294Q05JA':'before','ST295Q05JA':'after','ST016Q01NA':'life','ST034Q06TA':'lonely','BELONG':'social','ST034Q03TA':'belong_item','W_FSTUWT':'w'}
 if 'MALE' in m.column_names:mp['MALE']='male_alt'
 print(db,[(k,m.column_names_to_labels.get(k),m.variable_value_labels.get(k)) for k in ['ST034Q06TA','ST034Q03TA','ST294Q05JA','ST295Q05JA','MALE','ST004D01T']],flush=True)
 reps=[f'W_FSTURWT{i}' for i in range(1,81)];d,_=ps.read_sav(f,usecols=list(mp)+reps);d=d.rename(columns=mp)
 d['male']=valid(d.male_alt,0,1) if 'male_alt' in d else valid(d.sex,1,2)-1
 d['x']=valid(d.before,1,6)+valid(d.after,1,6)-2;d['age']=valid(d.age,14,17);d['ses']=valid(d.ses,-10,10)
 d['life']=valid(d.life,0,10);d['social']=valid(d.social,-10,10)
 # PISA agree/strongly agree coded 1,2 -> loneliness; non-endorsement is favorable.
 d['notlonely']=valid(d.lonely,1,4).map({1:0.,2:0.,3:1.,4:1.})
 d['belong_item']=valid(d.belong_item,1,4).map({1:1.,2:1.,3:0.,4:0.})
 return d,reps,6
def wquant(x,w,q):
 i=np.argsort(x);x=np.asarray(x)[i];w=np.asarray(w)[i];return np.interp(q,np.cumsum(w)/w.sum(),x)
def prepare(g,db,high):
 g=g.dropna(subset=['cluster','w','x']).copy();g=g[(g.w>0)&~pd.to_numeric(g.cluster,errors='coerce').isin([0,-1,9999997,9999998,9999999])]
 if g.empty:return g
 if db.startswith('PISA'):
  ok=g.ses.notna();q=wquant(g.loc[ok,'ses'],g.loc[ok,'w'],[.2,.8]) if ok.sum()>50 else [np.nan,np.nan]
  g['scat']=np.where(g.ses.notna(),np.where(g.ses<=q[0],0,np.where(g.ses>=q[1],2,1)),np.nan)
 else:g['scat']=g.ses-1
 g['acat']=np.where(g.x<=1,0,np.where(g.x>=high,2,1))
 return g
def context(g,seed,minimum):
 g=g.copy();cl=pd.factorize(g.cluster)[0];half=np.random.default_rng(seed).integers(0,2,len(g));u=cl*2+half;v=cl*2+1-half;size=2*(cl.max()+1);w=g.w.to_numpy(float)
 def agg(x):
  x=np.asarray(x,float);ok=np.isfinite(x);ww=w*ok;den=np.bincount(u,weights=ww,minlength=size)[v];num=np.bincount(u,weights=ww*np.where(ok,x,0),minlength=size)[v]
  return np.divide(num,den,out=np.full(len(g),np.nan),where=den>0)
 g['peer']=agg(g.x);g['peer_ses']=agg(g.scat);g['peer_male']=agg(g.male);g['fe']=u
 n=np.bincount(u,minlength=size)[v];g=g[n>=minimum].copy()
 if g.empty:return g
 mu=np.average(g.peer,weights=g.w);sd=np.sqrt(np.average((g.peer-mu)**2,weights=g.w))
 g['peer']=(g.peer-mu)/sd if sd>0 else np.nan
 return g
def fit(z,y,mode,reps):
 contextmode=mode.startswith('context');need=[y,'scat','acat','age','male','w']+(['peer','peer_ses','peer_male','fe'] if contextmode else [])
 br=bool(reps) and mode=='main'
 if br:need+=reps
 z=z.dropna(subset=need).copy();z=z[z.groupby('cluster').cluster.transform('size')>=5]
 if len(z)<400 or z.cluster.nunique()<20:return []
 cell=z.groupby(['scat','acat']).size().reindex(pd.MultiIndex.from_product([[0,1,2],[0,1,2]]),fill_value=0)
 if cell.min()<15:return []
 if not contextmode:z['fe']=pd.factorize(z.cluster)[0]
 z=z.sort_values('fe',kind='stable');f=z.fe.to_numpy();starts=np.r_[0,np.flatnonzero(f[1:]!=f[:-1])+1];idx=np.cumsum(np.r_[0,(f[1:]!=f[:-1]).astype(int)])
 s1=z.scat.eq(1).to_numpy(float);s2=z.scat.eq(2).to_numpy(float);a1=z.acat.eq(1).to_numpy(float);a2=z.acat.eq(2).to_numpy(float);sex=z.male.to_numpy(float)-.5;age=z.age.to_numpy(float)-np.average(z.age,weights=z.w)
 X=np.column_stack([s1,s2,a1,a2,s1*a1,s1*a2,s2*a1,s2*a2,sex,age,s1*sex,s2*sex,a1*sex,a2*sex,s1*age,s2*age,a1*age,a2*age])
 terms={'gap_inactive':{1:1},'gap_active':{1:1,7:1},'gap_change':{7:1},'activity_low_ses':{3:1},'activity_high_ses':{3:1,7:1}}
 if contextmode:
  peer=z.peer.to_numpy();soc=z.peer_ses.to_numpy();pm=z.peer_male.to_numpy()
  base=X[:,:8];X=np.column_stack([X,base*peer[:,None],base*soc[:,None],base*pm[:,None]])
  terms={'gap_context_inactive':{19:1},'gap_context_active':{19:1,25:1},'triple':{25:1}}
 Y=z[y].to_numpy(float);w0=z.w.to_numpy(float);scale=np.sqrt(np.average((Y-np.average(Y,weights=w0))**2,weights=w0)) if y in ['social','life'] else 1.
 if scale<=0:return []
 Y=Y/scale
 def dm(A,w,den):
  return A-(np.add.reduceat(A*w[:,None],starts,axis=0)/den[:,None])[idx]
 def calc(w):
  w=w/w.mean();den=np.add.reduceat(w,starts)
  if (den<=0).any():return None
  A=dm(X,w,den);B=dm(Y[:,None],w,den).ravel()
  gram=A.T@(w[:,None]*A)
  if np.linalg.matrix_rank(gram)<X.shape[1]:return None
  inv=np.linalg.inv(gram);b=inv@(A.T@(w*B))
  return b,A,B,inv,w
 result=calc(w0)
 if result is None:return []
 b,A,B,inv,w=result
 cl,ci=np.unique(z.cluster,return_inverse=True);G=len(cl);n=len(z);k=X.shape[1];df=n-k-len(starts)
 if df<=0:return []
 scores=np.zeros((G,k));np.add.at(scores,ci,A*(w*(B-A@b))[:,None]);V=inv@(scores.T@scores)@inv*G/(G-1)*(n-1)/df
 vb=None
 if br:
  rr=[]
  for r in reps:
   ans=calc(z[r].to_numpy(float))
   if ans is None:break
   rr.append(ans[0])
  if len(rr)==80:
   dd=np.asarray(rr)-b;vb=dd.T@dd/20
 out=[]
 for name,co in terms.items():
  c=np.zeros(k)
  for j,v in co.items():c[j]=v
  for method,cov in [('cluster',V),('BRR',vb)]:
   if cov is not None:out.append((name,method,n,G,float(c@b),float(np.sqrt(max(0,c@cov@c))),int(cell.min())))
 return out
def synth(r):
 out=[]
 for key,g in r.groupby(['db','mode','outcome','term','method']):
  g=g[np.isfinite(g.beta)&np.isfinite(g.se)];n=len(g)
  if n<5:continue
  x=g.beta.to_numpy();v=np.maximum(g.se.to_numpy()**2,1e-10);q=t.ppf(.975,n-1);mu=x.mean();h=q*x.std(ddof=1)/np.sqrt(n)
  def obj(tau2):
   w=1/(v+tau2);b=w@x/w.sum();return .5*(np.log(v+tau2).sum()+np.log(w.sum())+w@((x-b)**2))
  tau2=minimize_scalar(obj,bounds=(0,max(1e-8,10*x.var()+v.max())),method='bounded').x
  w=1/(v+tau2);re=w@x/w.sum();se=np.sqrt(max(1,w@((x-re)**2)/(n-1))/w.sum());rh=q*se;p=2*t.sf(abs(re/se),n-1)
  loo=(x.sum()-x)/(n-1)
  out.append([*key,n,g.n.sum(),g.clusters.sum(),mu,mu-h,mu+h,re,re-rh,re+rh,p,np.sqrt(tau2),int((x>0).sum()),loo.min(),loo.max()])
 return pd.DataFrame(out,columns='db mode outcome term method systems n clusters equal lo hi re re_lo re_hi p tau positive loo_min loo_max'.split())
def run(db):
 d,reps,high=load(db);rows=[];ys=[y for y in ['social','life','notlonely','belong_item'] if y in d]
 for site,g in d.groupby('site',sort=True):
  g=prepare(g,db,high)
  if len(g)<400:continue
  alt=g.copy();alt['acat']=np.where(alt.x<=2,0,np.where(alt.x>=high+1,2,1))
  ctx=context(g,20270102,7 if reps else 5)
  for mode,h in [('main',g),('alternate_cut',alt),('context',ctx)]:
   for y in ys:
    for result in fit(h,y,mode,reps):
     rows.append([db,str(site),mode,y,*result])
  print(db,site,len(rows),flush=True)
 r=pd.DataFrame(rows,columns='db site mode outcome term method n clusters beta se mincell'.split())
 r.to_csv(OUT/f'{db}_site.csv',index=False);synth(r).to_csv(OUT/f'{db}_summary.csv',index=False)
 print('DONE',db,len(d),len(r),flush=True)
if __name__=='__main__':
 for db in sys.argv[1:]:run(db)
