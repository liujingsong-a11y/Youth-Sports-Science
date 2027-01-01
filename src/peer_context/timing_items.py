"""Available-case itemwise estimates; 2022 has rotating 5-of-6 valid response patterns."""
import sys,pandas as pd
from timing_specificity import read,prep,est,OUT
import analyze as a
for db in sys.argv[1:]:
 d=read(db);rows=[]
 for site,g in d.groupby('site',sort=True):
  for y in [f'item{i}' for i in range(1,7)]:
   z=prep(g,[y])
   if z is None:continue
   for r in est(z,[y],'item_available'):rows.append([db,site,*r[:2],'specificity',*r[2:]])
 r=pd.DataFrame(rows,columns='db site mode outcome model term n clusters beta se nlow'.split())
 a.synth(r).to_csv(OUT/f'{db}_items_available.csv',index=False)
