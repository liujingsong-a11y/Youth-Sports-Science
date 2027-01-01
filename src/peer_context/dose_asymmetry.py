"""Six-wave exploratory physical activity frequency contrasts (not causal dose effects).
Survey-weighted categorical dose model, cluster fixed effects and sandwich.
"""
import sys
from pathlib import Path
import numpy as np,pandas as pd
import analyze as a
from extended_similarity import historical,demean
OUT=Path('results/dose_asymmetry');OUT.mkdir(parents=True,exist_ok=True)
def estimate(z,db,y,mode,ex='x'):
 p=db.startswith('PISA');K=10 if p else 7
 if ex!='x':K=5
 z=z.dropna(subset=[y,ex,'age','male','ses','w','cluster']).copy();z=z[z.w>0]
 # Remove singleton and small groups from FE; all pooled on same sample.
 n=z.groupby('cluster').cluster.transform('size')
 z=z[n>=(20 if mode=='large' else 5)]
 if len(z)<250:return []
 x=z[ex].to_numpy(int);cl=z.cluster.astype(str).to_numpy();w=z.w.to_numpy(float);w=w/w.mean();m=z.male.to_numpy(float)-.5
 # all categories with enough records in each system, no extrapolation.
 counts=np.bincount(x,minlength=K+1)
 if len(counts)!=K+1 or counts.min()<15:return []
 cat=np.column_stack([(x==i).astype(float) for i in range(1,K+1)])
 v=z[y].to_numpy(float)
 binary=y in ['social_ok','belong_item','lonely'];sign=-1 if y=='lonely' else 1
 if not binary:
  mn=np.average(v,weights=w);sd=np.sqrt(np.average((v-mn)**2,weights=w))
  if sd<=0:return []
  v=(v-mn)/sd
 v=v*sign
 age=z.age.to_numpy(float);ses=z.ses.to_numpy(float)
 X=np.column_stack([cat,cat*m[:,None],m,age,ses,age*m,ses*m])
 if ex!='x':
  other='after' if ex=='before' else 'before'
  xx=z[other].to_numpy(int)
  X=np.column_stack([X,*[(xx==i).astype(float) for i in range(1,6)]])
 if mode=='pooled':
  X=np.column_stack([X,np.ones(len(z))]);v2=v
 else:
  X=demean(X,w,cl);v2=demean(v,w,cl)
 keep=np.std(X,axis=0)>1e-10
 if mode=='pooled':keep[-1]=True
 if not keep[:2*K].all():return []
 r=a.fit(v2,X[:,keep],w,cl)
 if r is None:return []
 b,V,G=r
 if mode!='pooled':
  # Account for absorbed group intercept df atop HC1; still cluster-robust approximation.
  n,k=len(z),len(b)
  if n-k-G<=0:return []
  V*= (n-k)/(n-k-G)
 def c(a,b,sex=0):
  v=np.zeros(X.shape[1])
  if a:v[a-1]-=1;v[K+a-1]-=sex
  if b:v[b-1]+=1;v[K+b-1]+=sex
  return v
 if ex=='x':
  low=c(0,2);high=c(4,6);interior=c(1,3)
  rel_low=c(0,3 if p else 2);rel_high=c(6,9) if p else high
 else:
  low=c(0,2);high=c(3,5);interior=c(1,3);rel_low=low;rel_high=high
 terms={'low_gain':low,'high_gain':high,'asymmetry':low-high,
        'interior_asymmetry':interior-high,'relative_asymmetry':rel_low-rel_high,
        'relative_low_gain':rel_low,'relative_high_gain':rel_high,
        'interior_low_gain':interior,'sex_difference':(c(0,2,.5)-c(4 if ex=='x' else 3,6 if ex=='x' else 5,.5))-(c(0,2,-.5)-c(4 if ex=='x' else 3,6 if ex=='x' else 5,-.5)),
        'max_step':c(K-1,K)}
 if mode=='fe' and ex=='x':
  terms.update({f'level_{i}':c(0,i) for i in range(1,K+1)})
  terms.update({f'step_{i-1}_{i}':c(i-1,i) for i in range(1,K+1)})
 out=[]
 for name,C in terms.items():
  C=C[keep];se=np.sqrt(max(0,C@V@C));out.append((name,len(z),G,C@b,se,int((x<=1).sum())))
 return out
def run(db):
 p=db.startswith('PISA');old=db in ['HBSC2006','HBSC2014'];d=historical(db) if old else a.read(db)
 ymain='belong' if p else 'support'
 d['social_ok']=np.where(d[ymain].notna(),(d[ymain]>=-1 if p else d[ymain]>3).astype(float),np.nan)
 if p:
  d['before']=a.valid(d.before,1,6)-1;d['after']=a.valid(d.after,1,6)-1
 d=d[d.cluster.notna()];num=pd.to_numeric(d.cluster,errors='coerce');d=d[~num.isin([0,-1,9999997,9999998,9999999]) & (num.isna()|(num>0))]
 ys=[k for k in [ymain,'social_ok','belong_item','life','lonely'] if k in d];out=[]
 for site,g in d.groupby('site',sort=True):
  if old:g=g[g.groupby('cluster').cluster.transform('size')<=250]
  for y in ys:
   for mode in (['fe','pooled','large'] if y==ymain else ['fe']):
    for term,n,G,b,se,nlow in estimate(g,db,y,mode):
     out.append([db,site,mode,y,'sum',term,n,G,b,se,nlow])
   if p and y==ymain:
    # require both components valid on identical sample
    h=g.dropna(subset=['before','after'])
    for x in ['before','after']:
     for term,n,G,b,se,nlow in estimate(h,db,y,'fe',x):
      out.append([db,site,'fe',y,x,term,n,G,b,se,nlow])
 r=pd.DataFrame(out,columns='db site mode outcome model term n clusters beta se nlow'.split())
 a.synth(r).to_csv(OUT/f'{db}_summary.csv',index=False);r.to_csv(OUT/f'{db}_site.csv',index=False);print(db,len(d),len(r),flush=True)
if __name__=='__main__':
 for db in sys.argv[1:]:run(db)
