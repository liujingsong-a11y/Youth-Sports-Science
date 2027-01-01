"""Sensitivity: MALE sampling indicator (male vs female/other), not a female-only comparison."""
import numpy as np
import pandas as pd
import pyreadstat as ps
from pathlib import Path
import analyze as a
f=next(Path('data/raw/pisa').glob('*.sav'))
cols=['CNT','CNTSCHID','MALE','AGE','ESCS','ST294Q05JA','ST295Q05JA','W_FSTUWT']
_,m=ps.read_sav(f,metadataonly=True);reps=[k for k in m.column_names if k.startswith('W_FSTURWT')]
d,_=ps.read_sav(f,usecols=cols+reps)
d=d.rename(columns=dict(zip(cols,['site','u','sex','age','escs','before','after','w'])))
d['h']=1;counts=[]
for site,g in d.groupby('site'):
 n=len(g);g=a.ok(g,['sex','age','escs','before','after','w'],[('sex',0,1),('age',14,17),('before',1,6),('after',1,6)])
 counts.append([site,n,len(g)])
 g['male']=g.sex==1;g[['before','after']]-=1;g['y']=g.before+g.after
 a.run(g,'PISA',site,'male_vs_female_or_other',['age','escs'],[])
r=pd.DataFrame(a.rows,columns='db site mode metric n male female est se'.split())
a.summarize(r).to_csv(a.OUT/'pisa_male_other_summary.csv',index=False)
pd.DataFrame(counts,columns=['site','raw','complete']).to_csv(a.OUT/'pisa_male_other_audit.csv',index=False)
print(a.summarize(r)[['metric','systems','n','equal','lo','hi','positive']].round(4).to_string(index=False))
