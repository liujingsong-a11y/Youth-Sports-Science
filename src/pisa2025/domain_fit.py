"""Paired standardized interaction contrasts. Runs after bully_extract and domain_items."""
from pathlib import Path
import sys,numpy as np,pandas as pd
P=Path(__file__).resolve().parents[2];O=P/'results/pisa2025';yr=sys.argv[1]
R=P/'data/raw'/('pisa'+yr);d=pd.read_pickle(R/'bully.pkl');q=pd.read_pickle(R/'domain_items.pkl')
assert d[['CNT','CNTSTUID','ST034Q06TA']].equals(q[['CNT','CNTSTUID','ST034Q06TA']])
items=[f'ST034Q0{i}TA' for i in range(1,7)]
d[items]=q[items].where(q[items].isin([1,2,3,4]));del q
W=['W_FSTUWT']+[f'W_FSTURWT{i}' for i in range(1,81)]
B='ST038Q04NA ST038Q05NA ST038Q07NA ST038Q08NA'.split();S=['ST294Q05JA','ST295Q05JA'];C=['ST004D01T','AGE','GRADE','ESCS']
d['life']=d.ST016Q01NA.where(d.ST016Q01NA.between(0,10))
d['sport']=d[S].sum(axis=1)-2;d['bul']=d[B].max(axis=1)
ok=d[S].isin(range(1,7)).all(axis=1)&d[B].isin(range(1,5)).all(axis=1)&d.ST004D01T.isin([1,2])&d[C+['CNTSCHID','life','BELONG']].notna().all(axis=1)&(d[W[0]]>0)&d[W].ge(0).all(axis=1)
old=pd.read_csv(O/f'bully_estimates_{yr}.csv').query("model=='any'").set_index(['system','outcome'])
rows=[];checks=[]
def fit(f,model):
 g=f if model=='expanded' else f.dropna(subset=['ST034Q06TA'])
 if model=='items':g=g[g[items[:5]].notna().sum(axis=1)>=4]
 if model.startswith('single'):g=g.dropna(subset=[items[int(model[-1])-1]])
 if model=='overlap':
  cell=2*(g.bul>=3).astype(int)+(g.sport>0).astype(int)
  g=g[cell.groupby(g.CNTSCHID).transform('nunique')==4]
 n=len(g);v=(g.bul.to_numpy()>=(4 if model=='weekly' else 3)).astype(float)
 x=(g.sport.to_numpy()>0).astype(float)
 if n<500 or min(v.sum(),n-v.sum())<80 or np.bincount((2*v+x).astype(int),minlength=4).min()<20:return
 if model=='frequency':x=g.sport.to_numpy()/2
 h=pd.factorize(g.CNTSCHID)[0];z=g[C].to_numpy(float);z-=z.mean(0)
 X=np.column_stack([x,x*v,v,z])
 if model in ['strict','overlap']:
  h=pd.factorize(2*h+v)[0];X=np.column_stack([x,x*v,z,z*x[:,None],z*v[:,None]])
 Y=g[['life','BELONG']].to_numpy(float);labels=['life','belong']
 if model=='rank':Y=pd.DataFrame(Y).rank(method='average').to_numpy(float)
 if model=='items':
  a=g[items].to_numpy(float);a[:,[1,2,4]]=5-a[:,[1,2,4]]
  Y=np.column_stack([Y,np.nanmean(a[:,:5],1),np.nanmean(a[:,[1,2,4]],1),np.nanmean(a[:,[0,3,5]],1),np.nanmean(a,1)])
  labels+=['omit_lonely','positive','negative','raw6'] 
 if model.startswith('single'):
  i=int(model[-1]);a=g[items[i-1]].to_numpy(float)
  Y=np.column_stack([Y,5-a if i in [2,3,5] else a]);labels+=['item'+str(i)]
 reps=[];raw=[]
 for w in g[W if model=='main' else W[:1]].to_numpy(float).T:
  w=np.ascontiguousarray(w);den=np.maximum(np.bincount(h,weights=w),1e-12)
  Xd=X-np.array([np.bincount(h,weights=j*w)/den for j in X.T]).T[h]
  cross=Xd.T*w;G=cross@Xd
  inv=np.linalg.pinv(G,rcond=1e-10);assert abs((inv@G)[1,1]-1)<1e-6
  b=(inv[1]@cross)@Y
  sd=np.sqrt(np.average((Y-np.average(Y,axis=0,weights=w))**2,axis=0,weights=w))
  zscore=b/sd;raw.append(b)
  reps.append(np.r_[zscore,zscore[0]-zscore[1:],*([zscore[3]-zscore[4],zscore[5]-zscore[1],zscore[5]-zscore[2]] if model=='items' else [])])
 reps=np.array(reps);raw=np.array(raw)
 if model=='main':
  for i,k in enumerate(['life','BELONG']):
   rec=old.loc[(c,k)];assert n==rec.n
   checks.append([yr,c,k,abs(raw[0,i]-rec.interaction),abs(np.sqrt(.05*((raw[1:,i]-raw[0,i])**2).sum())-rec.se_interaction)])
 names=labels+['life_minus_'+k for k in labels[1:]]+(['positive_minus_negative','raw6_minus_index','raw6_minus_omit'] if model=='items' else [])
 for j,k in enumerate(names):
  se=np.sqrt(.05*((reps[1:,j]-reps[0,j])**2).sum()) if len(reps)>1 else np.nan
  rows.append([yr,c,model,k,n,int(v.sum()),g.CNTSCHID.nunique(),reps[0,j],se])
for c,f in d[ok].groupby('CNT'):
 if c not in old.index.get_level_values(0):continue
 for model in ['main','strict','weekly','overlap','rank','frequency','expanded','items']+['single'+str(i) for i in range(1,7)]:fit(f,model)
 print(c,flush=True)
a=pd.DataFrame(checks,columns=['year','system','outcome','err','se_err']);assert a[['err','se_err']].max().max()<1e-7
a.to_csv(O/f'domain_verification_{yr}.csv',index=False)
pd.DataFrame(rows,columns='year system model outcome n frequent schools b se'.split()).to_csv(O/f'domain_systems_{yr}.csv',index=False)
