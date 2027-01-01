"""HBSC specificity and direct item robustness; shared samples and country units."""
import analyze as a
import pandas as pd,numpy as np
from scipy.stats import t
rows=[]
for db in ['HBSC2018','HBSC2022']:
 d,reps,high=a.load(db)
 for site,g in d.groupby('site'):
  g=a.prepare(g,db,high)
  if len(g)<400:continue
  g['accept']=a.valid(g.studaccept,1,5).map({1:1.,2:1.,3:0.,4:0.,5:0.})
  g['strong_accept']=a.valid(g.studaccept,1,5).map({1:1.,2:0.,3:0.,4:0.,5:0.})
  same=g.dropna(subset=['social','life','scat','acat','age','male','w']).copy()
  same=same[same.groupby('cluster').cluster.transform('size')>=5]
  if len(same)>=400:
   def zs(y):
    v=same[y].to_numpy();w=same.w.to_numpy();m=np.average(v,weights=w);s=np.sqrt(np.average((v-m)**2,weights=w));return (v-m)/s if s>0 else np.full(len(v),np.nan)
   same['social_minus_life']=zs('social')-zs('life')
  for y,h in [('accept',g),('strong_accept',g),('social_minus_life',same)]:
   if y not in h:continue
   for result in a.fit(h,y,'main',[]):
    rows.append([db,str(site),'item_specificity',y,*result])
r=pd.DataFrame(rows,columns='db site mode outcome term method n clusters beta se mincell'.split())
r.to_csv(a.OUT/'HBSC_item_site.csv',index=False);a.synth(r).to_csv(a.OUT/'HBSC_item_summary.csv',index=False)
# Average two wave estimates within same country/system; do not claim independent country-wave observations.
p=[pd.read_csv(a.OUT/f'HBSC{y}_site.csv') for y in [2018,2022]]
rr=[]
for mode in ['main','alternate_cut','context']:
 for y in ['social','life']:
  term='triple' if mode=='context' else 'gap_change'
  z=p[0][(p[0]['mode']==mode)&(p[0].outcome==y)&(p[0].term==term)].merge(p[1][(p[1]['mode']==mode)&(p[1].outcome==y)&(p[1].term==term)],on='site')
  v=(z.beta_x+z.beta_y)/2;n=len(v);se=v.std(ddof=1)/np.sqrt(n);h=t.ppf(.975,n-1)*se
  rr.append([mode,y,term,n,v.mean(),v.mean()-h,v.mean()+h,2*t.sf(abs(v.mean()/se),n-1),int(((z.beta_x>0)&(z.beta_y>0)).sum()),z.beta_x.corr(z.beta_y)])
pd.DataFrame(rr,columns='mode outcome term matched_sites equal lo hi p both_positive correlation'.split()).to_csv(a.OUT/'HBSC_matched_systems.csv',index=False)
