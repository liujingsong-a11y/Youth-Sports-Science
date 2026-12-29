"""Run at repo root after placing authorized GSHS .dta files in data/raw/gshs. Aggregate outputs only."""
import numpy as np,pandas as pd,pyreadstat as p
from pathlib import Path
from scipy.stats import t
rows=[]
for site in ['Brunei2019','Fiji2016','SaintLucia2018','Rodrigues2019']:
 d,m=p.read_dta('data/raw/gshs/'+site+'.dta');d.columns=d.columns.str.lower()
 labs={k.lower():v for k,v in m.variable_value_labels.items()};assert 'body' in labs['q21'][7].lower()
 for k in ['q49','q50','q51']:assert labs[k][1]=='0 days'
 d=d['q1 q2 q20 q21 q49 q50 q51 weight stratum psu'.split()]
 for mod in ['base','consistent','victims','psu']:
  g=d.dropna(subset=[k for k in d if k!='q20']).copy()
  if mod=='consistent':g=g[g.q20.notna()&((g.q20==1)==(g.q21==1))]
  if mod=='victims':g=g[(g.q21>1)&(g.q20>1)]
  w=g.weight.to_numpy();assert min(w)>0
  X=np.column_stack([np.ones(len(g)),g.q21==7,pd.get_dummies(g.q1,drop_first=True),g.q2==2])
  if mod=='victims':X=np.c_[X,pd.get_dummies(g.q20,drop_first=True).to_numpy(float)]
  else:X=np.c_[X,((g.q21>1)&(g.q21!=7)).astype(float)]
  Y=(g[['q51','q50','q49']].to_numpy()==1).astype(float);Y=np.c_[Y,Y[:,0]-Y[:,1]]
  if mod=='psu':
   h=pd.factorize(pd.MultiIndex.from_frame(g[['stratum','psu']]))[0]
   def dm(M):return M-np.array([np.bincount(h,weights=w*j)/np.bincount(h,weights=w) for j in M.T]).T[h]
   X=dm(X);Y=dm(Y)
  inv=np.linalg.pinv((X.T*w)@X);b=inv@(X.T*w)@Y
  scores=(Y-X@b)*((X@inv[1])*w)[:,None]
  s=pd.DataFrame(scores).groupby([g.stratum.values,g.psu.values]).sum()
  var=0;df=0
  for _,a in s.groupby(level=0):
   if len(a)>1:var+=len(a)*a.var().values;df+=len(a)-1
  for j,k in enumerate(['noPE','noTravel','no60','paired']):
   rows.append([site,mod,k,len(g),int((g.q21==7).sum()),b[1,j],np.sqrt(var[j]),df])
r=pd.DataFrame(rows,columns='site model outcome n appearance b se df'.split());r.to_csv('results/gshs/appearance_sites.csv',index=False)
out=[]
for (m,k),g in r.groupby(['model','outcome']):
 for a in [g,g.iloc[:3]]:
  x=a.b;n=len(a);mu=x.mean();se=max(x.sem(),np.sqrt(sum(a.se**2))/n);hw=t.ppf(.975,n-1)*se
  out.append([m,k,n,a.n.sum(),a.appearance.sum(),mu,mu-hw,mu+hw])
q=pd.DataFrame(out,columns='model outcome sites n appearance mean lo hi'.split());q.to_csv('results/gshs/appearance_summary.csv',index=False)
print(q[(q.sites==4)|(q.outcome=='paired')].round(4).to_string(index=False));print(r.query("model=='base' and outcome=='paired'"))
