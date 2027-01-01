"""Exploratory activity-context moderation: cross-fit half-group fixed effects.
Run from root. Only wave/system aggregate results returned; raw data local.
"""
import sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
import analyze as a
from extended_similarity import historical,demean
OUT=Path('results/peer_gap');OUT.mkdir(parents=True,exist_ok=True)
def contexts(g,db,seed):
    g=g.dropna(subset=['cluster','x','w']).copy();g=g[g.w>0].copy()
    if not len(g):return g
    h=pd.factorize(g.cluster)[0];x=g.x.to_numpy();w=g.w.to_numpy()
    half=np.random.default_rng(seed).integers(0,2,len(g));u=2*h+half;v=2*h+1-half
    size=2*(h.max()+1);g['halfgroup']=u
    def mean(y):
        ok=np.isfinite(y);ww=np.where(ok,w,0);den=np.bincount(u,weights=ww,minlength=size)[v]
        num=np.bincount(u,weights=np.where(ok,y,0)*ww,minlength=size)[v]
        return np.divide(num,den,out=np.full(len(g),np.nan),where=den>0)
    g['peer']=mean(x);g['high']=mean((x>=(6 if db.startswith('PISA') else 5)).astype(float))*10
    g['sd']=np.sqrt(np.maximum(0,mean(x*x)-g.peer**2));g['pses']=mean(g.ses.to_numpy());g['pmale']=mean(g.male.to_numpy())
    return g[np.bincount(u,minlength=size)[v]>=(7 if db.startswith('PISA') else 5)]
def run(db):
    old=db in ['HBSC2006','HBSC2014'];d=historical(db) if old else a.read(db)
    ymain='belong' if db.startswith('PISA') else 'support'
    ys=[y for y in [ymain,'life','lonely','belong_item'] if y in d]
    rows=[]
    for site,g in d.groupby('site',sort=True):
        if old:g=g[g.groupby('cluster').cluster.transform('size')<=250]
        for seed in [20270102,20270103]:
            h=contexts(g,db,seed)
            if len(h)<250:continue
            for y in ys:
                q=h.dropna(subset=[y,'age','male','ses','peer','high','sd','pses','pmale','w'])
                if len(q)<250:continue
                models=[('main',1,'peer',False)]
                if y==ymain and seed==20270102:models += [('zero',0,'peer',False),('low2',2,'peer',False),('highshare',1,'high',False),('overlap',1,'peer',True)]
                if seed==20270103 and y!=ymain:continue
                for name,cut,ex,overlap in models:
                    z=q;low=(q.x<=cut)
                    if overlap:
                        nlow=low.groupby(q.halfgroup).transform('sum');n=q.groupby('halfgroup').halfgroup.transform('size')
                        z=q[(nlow>=2)&(n-nlow>=2)]
                    if len(z)<250:continue
                    low=(z.x<=cut).to_numpy(float);m=z.male.to_numpy(float)-.5;w=z.w.to_numpy(float);w=w/w.mean()
                    if min(low.sum(),len(low)-low.sum())<30:continue
                    u=z.halfgroup.to_numpy();cl=z.cluster.astype(str).to_numpy();yy=z[y].to_numpy(float)
                    cat=pd.get_dummies(z.x.astype(int),drop_first=True,dtype=float).to_numpy()
                    peer=z[ex].to_numpy(float);peer=peer-np.average(peer,weights=w)
                    age=z.age.to_numpy(float,copy=True);age-=np.average(age,weights=w)
                    ses=z.ses.to_numpy(float,copy=True);ses-=np.average(ses,weights=w)
                    ps=z.pses.to_numpy(float,copy=True);ps-=np.average(ps,weights=w)
                    pm=z.pmale.to_numpy(float,copy=True);pm-=np.average(pm,weights=w)
                    sd=z.sd.to_numpy(float,copy=True);sd-=np.average(sd,weights=w)
                    # Within half-group contrast, all context main effects absorbed.
                    # Categorical own frequency x sex, demographic adjustments,
                    # low x context and sex x context including composition/dispersion.
                    ctrl=np.column_stack([cat,cat*m[:,None],m,age,ses,age*m,ses*m,low*age,low*ses,
                        low*ps,low*pm,low*sd,m*ps,m*pm,m*sd,low*m*ps,low*m*pm,low*m*sd])
                    X=np.column_stack([ctrl,peer*m,peer*low,peer*low*m])
                    X=demean(X,w,u);yy=demean(yy,w,u)
                    keep=np.std(X,axis=0)>1e-9
                    if not keep[-3:].all():continue
                    X=X[:,keep];r=a.fit(yy,X,w,cl)
                    if r is None:continue
                    b,V,G=r
                    for term,c in [('gap',np.array([0,1,0.])),('sex_difference',np.array([0,0,1.])),('girls_gap',np.array([0,1,-.5])),('boys_gap',np.array([0,1,.5]))]:
                        v=np.r_[np.zeros(len(b)-3),c];rows.append([db,site,f'seed{seed}',y,name,term,len(z),G,v@b,np.sqrt(max(0,v@V@v)),int(low.sum())])
    r=pd.DataFrame(rows,columns='db site mode outcome model term n clusters beta se nlow'.split());a.synth(r).to_csv(OUT/f'{db}_summary.csv',index=False)
    r.to_csv(OUT/f'{db}_site.csv',index=False);print(db,len(d),len(r),flush=True)
if __name__=='__main__':
    for db in sys.argv[1:]:run(db)
