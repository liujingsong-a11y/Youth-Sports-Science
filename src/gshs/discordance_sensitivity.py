from pathlib import Path
import pandas as pd,numpy as np
from scipy.stats import t
O=Path('results/gshs_discordance');d=pd.read_csv(O/'site.csv');rows=[]
for mode in ['main','within','profile','profile_within']:
 for term in ['pe_minus_travel_notlonely_many','pe_minus_travel_lonely_many_cond','pe_minus_travel_friend_interaction']:
  g=d[(d['mode']==mode)&(d.term==term)].copy()
  g['latin_caribbean']=g.site.str.startswith(('Argentina','Bolivia','Panama','SaintLucia','SaintVincent','Uruguay'))
  for split,h in [('all',g),('without_argentina',g[~g.site.str.startswith('Argentina')]),('latin_caribbean',g[g.latin_caribbean]),('other',g[~g.latin_caribbean]),('2016_2018',g[g.site.str[-4:].astype(int)<=2018]),('2019_2023',g[g.site.str[-4:].astype(int)>=2019])]:
   k=len(h)
   if k<3:continue
   x=h.beta;se=x.std(ddof=1)/np.sqrt(k);c=t.ppf(.975,k-1)*se
   rows.append([mode,term,split,k,h.n.sum(),x.mean(),x.mean()-c,x.mean()+c,2*t.sf(abs(x.mean()/se),k-1),int((x>0).sum())])
r=pd.DataFrame(rows,columns='mode term subset sites n beta lo hi p positive'.split());r.to_csv(O/'sensitivity.csv',index=False,float_format='%.10g')
print(r[(r['mode']=='profile_within')&(r.term=='pe_minus_travel_notlonely_many')].to_string(index=False))
