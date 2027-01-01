"""Exact BRR heterogeneity by ESCS and sex in uncensored same-school/total cells."""
import sys,pandas as pd
from timing_brr import load,fit,OUT
import analyze as a
for db in sys.argv[1:]:
 d,reps=load(db);rows=[]
 for site,g in d.groupby('site',sort=True):
  for mode in ['hetero','hetero_adjusted']:
   r=fit(g,'belong',mode,reps,True)
   if r is None:continue
   for term,n,G,b,se,sb,nlow,groups in r:
    rows.append([db,site,mode,'belong','timing_brr',term,n,G,b,sb,nlow])
  print(db,site,len(rows),flush=True)
 r=pd.DataFrame(rows,columns='db site mode outcome model term n clusters beta se nlow'.split())
 a.synth(r).to_csv(OUT/f'{db}_hetero.csv',index=False);r.to_csv(OUT/f'{db}_hetero_site.csv',index=False)
