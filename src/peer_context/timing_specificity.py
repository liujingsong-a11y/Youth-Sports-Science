"""Exact-school/frequency timing heterogeneity and six item outcome specificity.
Exploratory, final-weight cluster-robust standard errors (not BRR).
"""
import sys
from pathlib import Path
import numpy as np,pandas as pd,pyreadstat as ps
import analyze as a
from extended_similarity import demean
OUT=Path('results/timing_brr');OUT.mkdir(parents=True,exist_ok=True)
def read(db):
 f=next(Path('data/raw/pisa' if db.endswith('2025') else 'data/raw/pisa2022').glob('*.[sS][aA][vV]'));_,m=ps.read_sav(f,metadataonly=True)
 mp={'CNT':'site','CNTSCHID':'cluster','AGE':'age','ESCS':'ses','ST004D01T':'sex','ST294Q05JA':'before','ST295Q05JA':'after','BELONG':'belong','W_FSTUWT':'w'}
 mp.update({f'ST034Q{i:02d}TA':f'item{i}' for i in range(1,7)})
 if 'MALE' in m.column_names:mp['MALE']='male_alt'
 d,_=ps.read_sav(f,usecols=list(mp));d=d.rename(columns=mp)
 d['male']=a.valid(d.male_alt,0,1) if 'male_alt' in d else a.valid(d.sex,1,2)-1
 for x in ['before','after']:d[x]=a.valid(d[x],1,5)-1
 d['total']=d.before+d.after;d['age']=a.valid(d.age,14,17);d['ses']=a.valid(d.ses,-10,10);d['belong']=a.valid(d.belong,-10,10)
 for i in range(1,7):
  v=a.valid(d[f'item{i}'],1,4);d[f'item{i}']=v.map({1:0.,2:0.,3:1.,4:1.}) if i in [1,4,6] else v.map({1:1.,2:1.,3:0.,4:0.})
 d=d[d.cluster.notna()&~pd.to_numeric(d.cluster,errors='coerce').isin([0,-1,9999997,9999998,9999999])]
 return d
def prep(g,ys):
 z=g.dropna(subset=['before','after','total','male','ses','age','w']+ys).copy();z=z[z.w>0]
 z=z[z.groupby('cluster').cluster.transform('size')>=5]
 if len(z)<250:return None
 z['fe']=pd.factorize(pd.MultiIndex.from_arrays([z.cluster,z.total]))[0]
 z=z[z.groupby('fe').after.transform('nunique')>=2].copy()
 if len(z)<250:return None
 return z
def est(z,ys,mode):
 w=z.w.to_numpy(float);w=w/w.mean();m=z.male.to_numpy(float)-.5;age=z.age.to_numpy(float);s=z.ses.to_numpy(float);s=(s-np.average(s,weights=w))/np.sqrt(np.average((s-np.average(s,weights=w))**2,weights=w));aft=z.after.to_numpy(float)
 cat=pd.get_dummies(z.total.astype(int),drop_first=True,dtype=float).to_numpy();ctrl=np.column_stack([cat*m[:,None],cat*s[:,None],m,s,age,m*age,m*s])
 X=np.column_stack([ctrl,aft,aft*m,aft*s]);cl=z.cluster.astype(str).to_numpy();u=z.fe.to_numpy()
 X=demean(X,w,u);keep=X.std(0)>1e-10
 if not keep[-3:].all():return []
 X=X[:,keep];r=[]
 for y in ys:
  v=z[y].to_numpy(float)
  if y=='belong':
   mu=np.average(v,weights=w);sd=np.sqrt(np.average((v-mu)**2,weights=w))
   if sd<=0:continue
   v=(v-mu)/sd
  v=demean(v,w,u);f=a.fit(v,X,w,cl)
  if f is None:continue
  b,V,G=f;df=len(z)-X.shape[1]-z.fe.nunique()
  if df<=0:continue
  V*= (len(z)-X.shape[1])/df
  for term,c in [('shift_after',[1,0,0]),('sex_difference',[0,1,0]),('ses_interaction',[0,0,1]),('low_ses',[1,0,-1]),('high_ses',[1,0,1])]:
   c=np.r_[np.zeros(len(b)-3),c];r.append([mode,y,term,len(z),G,c@b,np.sqrt(max(0,c@V@c)),int((z.total<=1).sum())])
 return r
if __name__=="__main__":
 for db in sys.argv[1:]:
  d=read(db);rows=[]
  for site,g in d.groupby('site',sort=True):
   z=prep(g,['belong'])
   if z is not None:
    for r in est(z,['belong'],'exact_heterogeneity'):rows.append([db,site,*r[:2],'specificity',*r[2:]])
    for n in range(1,8):
     h=z[z.total==n]
     if len(h)<250:continue
     for r in est(h,['belong'],f'total_{n}'):rows.append([db,site,*r[:2],'specificity',*r[2:]])
   cols=[f'item{i}' for i in range(1,7)];z=prep(g,cols)
   if z is not None:
    z['positive']=z[['item2','item3','item5']].mean(axis=1);z['negative_absence']=z[['item1','item4','item6']].mean(axis=1);z['positive_minus_negative']=z.positive-z.negative_absence
    for r in est(z,cols+['positive','negative_absence','positive_minus_negative'],'items'):rows.append([db,site,*r[:2],'specificity',*r[2:]])
  r=pd.DataFrame(rows,columns='db site mode outcome model term n clusters beta se nlow'.split());a.synth(r).to_csv(OUT/f'{db}_specificity.csv',index=False);r.to_csv(OUT/f'{db}_specificity_site.csv',index=False);print(db,len(r),flush=True)
