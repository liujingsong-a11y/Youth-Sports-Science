"""Exploratory robustness, historical HBSC replication, group FE and alternate similarity definitions.
Final student weights, system-specific WLS, cluster sandwich; group FE estimates within-group contrasts.
"""
import sys,zipfile
import numpy as np,pandas as pd
from pathlib import Path
import analyze as a
OUT=Path('results/peer_similarity');OUT.mkdir(parents=True,exist_ok=True)
def historical(db):
 year=db[-4:];z=zipfile.ZipFile('raw/Allrounds_CSV.zip')
 f=next(k for k in z.namelist() if k.startswith('HBSC'+year) and k.endswith('.csv'))
 col=['countryno','cluster','classid','schoolno','classno','sampleweights','weight','sex','agecat','welloff','physact60','lifesat','studaccept','studtogether','studhelpful']
 d=pd.read_csv(z.open(f),sep=';' if year=='2014' else ',',usecols=lambda c:c.lower() in col,dtype=str,encoding_errors='replace')
 d.columns=d.columns.str.lower();d=d.apply(lambda s:pd.to_numeric(s.str.replace(',','.',regex=False),errors='coerce'))
 k='classid' if year=='2014' else 'cluster'
 d=d.rename(columns={'countryno':'site',k:'cluster','weight' if year=='2014' else 'sampleweights':'w','agecat':'age','welloff':'ses','physact60':'x','lifesat':'life'})
 d['male']=2-a.valid(d.sex,1,2);d['age']=a.valid(d.age,1,3);d['ses']=6-a.valid(d.ses,1,5);d['x']=a.valid(d.x,0,7);d['life']=a.valid(d.life,0,10)
 d['support']=6-d[['studaccept','studtogether','studhelpful']].where(d[['studaccept','studtogether','studhelpful']].apply(lambda s:s.between(1,5))).mean(axis=1,skipna=False)
 d=d[d.cluster>0];return d
def context(g,split,minimum):
 g=g.dropna(subset=['site','cluster','x','w']);g=g[g.w>0].copy()
 if not len(g):return g
 h=pd.factorize(g.cluster)[0];w=g.w.to_numpy(float);x=g.x.to_numpy(int)
 # same fixed seed as prior disjoint-half model
 half=np.random.default_rng(20270101).integers(0,2,len(g)) if split else np.zeros(len(g),int)
 u=2*h+half if split else h;v=2*h+1-half if split else h;size=int(max(u.max(),v.max()))+1
 bins=int(x.max())+1;tab=np.bincount(u*bins+x,weights=w,minlength=size*bins).reshape(size,bins)
 dist=tab[v].copy()
 if not split:dist[np.arange(len(g)),x]-=w
 den=dist.sum(1);freq=np.divide(dist,den[:,None],out=np.full_like(dist,np.nan),where=den[:,None]>0)
 delta=np.arange(bins)[None,:]-x[:,None]
 g['tie']=np.sum(freq*(delta==0),axis=1)
 g['near']=np.sum(freq*(np.abs(delta)<=1),axis=1)
 g['adjacent']=g.near-g.tie
 g['rank']=np.sum(freq*(delta>0),axis=1)+.5*g.tie
 g['distance']=np.sum(freq*np.abs(delta),axis=1)
 g['peer']=freq@np.arange(bins)
 g['sd']=np.sqrt(np.maximum(0,freq@(np.arange(bins)**2)-g.peer**2))
 g['edge']=freq[:,0]+freq[:,-1]
 g['concentration']=np.sum(freq**2,axis=1)
 g['npeer']=np.bincount(u,minlength=size)[v]-(0 if split else 1)
 def aggregate(vv):
  vv=np.asarray(vv,float);ok=np.isfinite(vv);ww=np.where(ok,w,0);vals=np.where(ok,vv,0)
  den=np.bincount(u,weights=ww,minlength=size)[v];num=np.bincount(u,weights=ww*vals,minlength=size)[v]
  if not split:den-=ww;num-=ww*vals
  return np.divide(num,den,out=np.full(len(g),np.nan),where=den>0)
 g['peer_ses']=aggregate(g.ses);g['peer_male']=aggregate(g.male)
 # Exclude suspicious oversized HBSC groups separately (historical only in caller).
 return g[g.npeer>=minimum]
def demean(v,w,cl):
 idx=pd.factorize(cl)[0];den=np.bincount(idx,weights=w)
 if v.ndim==1:return v-np.bincount(idx,weights=w*v)[idx]/den[idx]
 return np.column_stack([v[:,j]-np.bincount(idx,weights=w*v[:,j])[idx]/den[idx] for j in range(v.shape[1])])
def run(db):
 historical_wave=db in ['HBSC2006','HBSC2014']
 d=historical(db) if historical_wave else a.read(db)
 ys=[k for k in ['life','lonely','belong','belong_item','support'] if k in d]
 out=[];audit=[]
 for site,g in d.groupby('site',sort=True):
  if historical_wave:
   n=g.groupby('cluster').cluster.transform('size');g=g[n<=250]
  for mode in ['loo','split']:
   h=context(g,mode=='split',(7 if db.startswith('PISA') else 5) if mode=='split' else (14 if db.startswith('PISA') else 9))
   if len(h)<250:continue
   for y in ys:
    q=h.dropna(subset=[y,'age','male','ses','tie','near','rank','distance','peer','sd','edge','concentration','peer_ses','peer_male','w'])
    if len(q)<250:continue
    audit.append([db,site,mode,y,len(g),len(q),q.cluster.nunique()])
    for tag,subset,fe,shape,term in [
       ('tie',False,False,False,'tie'),('near',False,False,False,'near'),
       ('distance',False,False,False,'distance'),('tie_shape',False,False,True,'tie'),
       ('near_shape',False,False,True,'near'),('tie_interior',True,False,True,'tie'),
       ('near_interior',True,False,True,'near'),('tie_fe',False,True,True,'tie'),
       ('near_fe',False,True,True,'near')]:
     # Restrict interior responses, not peers; denominators still all valid group respondents.
     z=q[(q.x>0)&(q.x<(10 if db.startswith('PISA') else 7))] if subset else q
     if len(z)<250:continue
     w=z.w.to_numpy(float);w=w/w.mean();cl=z.cluster.astype(str).to_numpy();yv=z[y].to_numpy(float)
     dummy=pd.get_dummies(z.x.astype(int),drop_first=True,dtype=float).to_numpy()
     ctrl=np.column_stack([dummy,z.age,z.male,z.ses,z.peer_ses,z.peer_male,z.peer,z['rank']*10])
     if shape:ctrl=np.column_stack([ctrl,z.sd,z.edge,z.concentration])
     v=z[term].to_numpy(float)*(1 if term=='distance' else 10)
     X=np.column_stack([ctrl,v])
     if fe:
      X=demean(X,w,cl);yv=demean(yv,w,cl)
      keep=np.std(X,axis=0)>1e-10
      if not keep[-1]:continue
      X=X[:,keep]
     else:X=np.column_stack([np.ones(len(z)),X])
     r=a.fit(yv,X,w,cl)
     if r is None:continue
     b,V,G=r;out.append([db,site,mode,y,tag,term,len(z),G,b[-1],np.sqrt(max(0,V[-1,-1])),int((z.x<=1).sum())])
 r=pd.DataFrame(out,columns='db site mode outcome model term n clusters beta se nlow'.split())
 a.synth(r).to_csv(OUT/f'{db}_summary.csv',index=False)
 r.to_csv(OUT/f'{db}_site.csv',index=False)
 pd.DataFrame(audit,columns='db site mode outcome raw valid clusters'.split()).to_csv(OUT/f'{db}_audit.csv',index=False)
 print(db,len(d),len(r),flush=True)
if __name__=='__main__':
 for db in sys.argv[1:]:run(db)
