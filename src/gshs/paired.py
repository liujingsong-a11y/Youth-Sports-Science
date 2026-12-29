"""From repository root, authorized .dta files under data/raw/gshs. No microdata exported."""
import pandas as pd,numpy as np,pyreadstat as p
from pathlib import Path
from scipy.stats import t
names=dict(zip('de_age de_sex pa_days pa_toschool pa_pe'.split(),'q1 q2 q49 q50 q51'.split()))
cols='q1 q2 q49 q50 q51 weight stratum psu'.split()
out=[];extra=[]
for f in sorted(Path('data/raw/gshs').glob('*.dta')):
 _,m=p.read_dta(f,metadataonly=True)
 fix=lambda k:names.get(k.lower(),k.lower())
 keys=[k for k in m.column_names if fix(k) in cols]
 d,m=p.read_dta(f,usecols=keys);d.columns=list(map(fix,d.columns))
 for k in keys:
  if fix(k) in cols[2:5]:assert m.variable_value_labels[k][1].startswith('0')
 g=d[cols].dropna();w=g.weight.to_numpy();assert w.min()>0
 assert set(g.q2)=={1,2}
 y=g.q49.to_numpy()-1
 for mode in ['base','within','regular']:
  vals=[]
  for sex in [0,1,2]:
   z=g if sex==0 else g[g.q2==sex]
   w=z.weight.to_numpy();y=z.q49.to_numpy()-1
   a=(z.q51.to_numpy()>(2 if mode=='regular' else 1)).astype(float)
   b=(z.q50.to_numpy()>(3 if mode=='regular' else 1)).astype(float)
   X=np.column_stack([np.ones(len(z)),a,b,a*b,pd.get_dummies(z.q1,drop_first=True),z.q2==2])
   Y=np.column_stack([y==0,y<5,y<7,(y>=1)&(y<=4)]).astype(float)
   if mode=='within':
    h=pd.factorize(pd.MultiIndex.from_frame(z[['stratum','psu']]))[0]
    def dm(M):return M-np.array([np.bincount(h,weights=j*w)/np.bincount(h,weights=w) for j in M.T]).T[h]
    X=dm(X);Y=dm(Y)
   G=(X.T*w)@X;inv=np.linalg.pinv(G);assert np.isclose((inv@G)[3,3],1)
   r=inv[3]@(X.T*w)@Y
   assert np.isclose(r[0]-r[1],-r[3])
   vals.append(np.r_[r[:3],r[0]-r[1],r[0]-r[2]])
  for typ,v in zip(['all','male','female','female_minus_male'],vals+[vals[2]-vals[1]]):
   for k,est in zip(['zero','below5','below7','zero_vs_below5','zero_vs_below7'],v):out.append([f.stem,mode,typ,k,100*est])
d=pd.DataFrame(out,columns=['site','model','group','metric','b']);rows=[]
for (m,k,l),g in d.groupby(['model','group','metric']):
 for s,z in [('all',g),('omit_two',g[~g.site.str.startswith(('Wallis','Thailand'))])]:
  x=z.b;n=len(x);b=x.mean();h=t.ppf(.975,n-1)*x.sem()
  rows.append([m,k,l,s,n,b,b-h,b+h,(x>0).sum(),2*t.sf(abs(b/x.sem()),n-1)])
q=pd.DataFrame(rows,columns='model group metric subset n b lo hi positive p'.split())
p=q.p.sort_values();q.loc[p.index,'holm120']=np.minimum(1,np.maximum.accumulate(p.values*np.arange(len(p),0,-1)))
q.to_csv('results/gshs/paired.csv',index=False)
print(q[((q.group=='all')&(q.metric=='zero_vs_below5'))|((q.model=='base')&(q.subset=='all')&((q.metric=='zero')|(q.group=='all')|(q.metric=='zero_vs_below5')))].round(4).to_string(index=False))
