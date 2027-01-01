"""PISA exploratory timing composition: after vs before frequency at equal coded total."""
import sys
from pathlib import Path
import numpy as np,pandas as pd
import pyreadstat as ps
import analyze as a
from extended_similarity import demean
OUT=Path('results/dose_asymmetry');OUT.mkdir(parents=True,exist_ok=True)
def load(db):
 year=db[-4:];f=next(Path('data/raw/pisa' if year=='2025' else 'data/raw/pisa2022').glob('*.[sS][aA][vV]'))
 _,meta=ps.read_sav(f,metadataonly=True)
 mapping={'CNT':'site','CNTSCHID':'cluster','AGE':'age','ESCS':'ses','ST004D01T':'sex','ST294Q05JA':'before','ST295Q05JA':'after','ST016Q01NA':'life','ST034Q06TA':'lonely','BELONG':'belong','ST034Q03TA':'belong_item','W_FSTUWT':'w','ST294Q04JA':'work_b','ST295Q04JA':'work_a'}
 if 'MALE' in meta.column_names:mapping['MALE']='male_alt'
 d,_=ps.read_sav(f,usecols=list(mapping));d=d.rename(columns=mapping)
 d['male']=a.valid(d.male_alt,0,1) if 'male_alt' in d else a.valid(d.sex,1,2)-1
 for x in ['before','after','work_b','work_a']:d[x]=a.valid(d[x],1,6)-1
 d['total']=d.before+d.after
 d['life']=a.valid(d.life,0,10);d['belong']=a.valid(d.belong,-10,10);d['age']=a.valid(d.age,14,17);d['ses']=a.valid(d.ses,-10,10)
 d['lonely']=a.valid(d.lonely,1,4).map({1:0.,2:0.,3:1.,4:1.})
 d['belong_item']=a.valid(d.belong_item,1,4).map({1:1.,2:1.,3:0.,4:0.})
 d=d[(d.cluster.notna())&~pd.to_numeric(d.cluster,errors='coerce').isin([0,-1,9999997,9999998,9999999])]
 return d
def fit(z,y,mode):
 z=z.dropna(subset=[y,'before','after','total','male','ses','age','w']).copy();z=z[z.w>0]
 if mode=='work':z=z.dropna(subset=['work_b','work_a'])
 if mode=='interior':z=z[z.total.between(2,8)]
 if mode=='exclusive':z=z[(z.total.between(1,5))&((z.before==0)|(z.after==0))]
 z=z[z.groupby('cluster').cluster.transform('size')>=5]
 if len(z)<250:return []
 w=z.w.to_numpy(float);w=w/w.mean();cl=z.cluster.astype(str).to_numpy();m=z.male.to_numpy(float)-.5
 tot=z.total.to_numpy(int);aft=z.after.to_numpy(float);age=z.age.to_numpy(float);ses=z.ses.to_numpy(float)
 cat=pd.get_dummies(tot,drop_first=True,dtype=float).to_numpy()
 # sum categories and sex-specific associations, identify timing at fixed coded total.
 ctrl=np.column_stack([cat,cat*m[:,None],m,age,ses,age*m,ses*m])
 if mode=='work':ctrl=np.column_stack([ctrl,pd.get_dummies(z.work_b,drop_first=True,dtype=float),pd.get_dummies(z.work_a,drop_first=True,dtype=float)])
 v=z[y].to_numpy(float)
 if y in ['belong','life']:
  mu=np.average(v,weights=w);sd=np.sqrt(np.average((v-mu)**2,weights=w))
  if sd<=0:return []
  v=(v-mu)/sd
 X=np.column_stack([ctrl,aft,aft*m])
 X=demean(X,w,cl);v=demean(v,w,cl);keep=np.std(X,axis=0)>1e-10
 if not keep[-2:].all():return []
 r=a.fit(v,X[:,keep],w,cl)
 if r is None:return []
 b,V,G=r;n=len(z);k=len(b)
 if n-k-G<=0:return []
 V*= (n-k)/(n-k-G)
 out=[]
 for name,c0 in [('shift_after',[1,0]),('sex_difference',[0,1]),('girls',[1,-.5]),('boys',[1,.5])]:
  c=np.r_[np.zeros(k-2),c0];out.append((name,n,G,c@b,np.sqrt(max(0,c@V@c)),int((tot<=1).sum())))
 return out
for db in sys.argv[1:]:
 d=load(db);rows=[]
 for site,g in d.groupby('site',sort=True):
  for y in ['belong','belong_item','life','lonely']:
   for mode in ['main','work','interior','exclusive'] if y=='belong' else ['main']:
    for term,n,G,b,se,nlow in fit(g,y,mode):
     rows.append([db,site,mode,y,'time_composition',term,n,G,b,se,nlow])
 r=pd.DataFrame(rows,columns='db site mode outcome model term n clusters beta se nlow'.split());a.synth(r).to_csv(OUT/f'{db}_timing.csv',index=False);r.to_csv(OUT/f'{db}_timing_site.csv',index=False);print(db,len(d),len(r),flush=True)
