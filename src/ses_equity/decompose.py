"""Exploratory symmetric decomposition of high-low SES social gap.
Run at repo root. Public/research-use raw inputs stay local.
"""
import sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
from scipy.optimize import minimize_scalar
import analyze as a
O=Path('results/ses_decomp');O.mkdir(parents=True,exist_ok=True)
TERMS=['total','distribution','conditional','low_activity_gap','differential_association','equalize_to_high_remaining','equalize_to_low_remaining','participation_high_gap','high_activity_gap','interaction','differential_minus_distribution']
# All components are signed, high minus low SES; no treatment-effect interpretation.
def components(p,m):
    pl,ph=p;ml,mh=m
    dp=ph-pl;dm=mh-ml;pb=(ph+pl)/2;mb=(mh+ml)/2
    dist=dp@mb;cond=pb@dm;baseline=dm[0];differ=pb@(dm-baseline)
    total=ph@mh-pl@ml
    assert np.isclose(total,dist+cond,atol=1e-8) and np.isclose(cond,baseline+differ,atol=1e-8)
    return np.array([total,dist,cond,baseline,differ,ph@dm,pl@dm,dp[-1],dm[-1],dm[-1]-dm[0],differ-dist])
def model(g,y,mode,reps,seed):
    # Same eligible outcome sample for both the distribution and outcome models.
    z=g.dropna(subset=[y,'scat','acat','age','male','w']+reps).copy()
    z=z[(z.scat.isin([0,2]))&z.w.gt(0)]
    # Strict overlap in SES within school; for sensitivity, all six cells represented.
    group=z.groupby('cluster')
    z=z[group.scat.transform('nunique').eq(2)&group.cluster.transform('size').ge(5)]
    if mode=='overlap':
        cell=z.scat*3+z.acat
        z=z[cell.groupby(z.cluster).transform('nunique').eq(6)]
    n=len(z);G=z.cluster.nunique()
    if n<400 or G<20:return
    count=z.groupby(['scat','acat']).size().reindex(pd.MultiIndex.from_product([[0,2],[0,1,2]]),fill_value=0)
    if count.min()<15:return
    z=z.sort_values('cluster',kind='stable')
    cl=z.cluster.to_numpy();starts=np.r_[0,np.flatnonzero(cl[1:]!=cl[:-1])+1];ix=np.cumsum(np.r_[0,(cl[1:]!=cl[:-1]).astype(int)])
    s=z.scat.eq(2).to_numpy(float);u=z.acat.eq(1).to_numpy(float);v=z.acat.eq(2).to_numpy(float)
    w0=z.w.to_numpy(float);age=z.age.to_numpy(float);sex=z.male.to_numpy(float)
    age-=np.average(age,weights=w0);sex-=np.average(sex,weights=w0)
    Y=z[y].to_numpy(float);sd=np.sqrt(np.average((Y-np.average(Y,weights=w0))**2,weights=w0)) if y in ['social','life'] else 1
    if sd<=0:return
    Y=Y/sd
    P=np.column_stack([u,v]);Xp=np.column_stack([s,age,sex,s*age,s*sex]);Xy=np.column_stack([s,u,v,s*u,s*v,age,sex,s*age,s*sex,u*age,v*age,u*sex,v*sex])
    def raw(w):
        prob=[];mu=[]
        for k in [0,1]:
            cps=[];means=[]
            for j in [0,1,2]:
                q=(s==k)&(z.acat.to_numpy()==j);den=w[q].sum()
                if den<=0:return
                cps.append(den);means.append(w[q]@Y[q]/den)
            prob.append(np.array(cps)/sum(cps));mu.append(means)
        return components(np.array(prob),np.array(mu))
    def adjusted(w):
        den=np.add.reduceat(w,starts)
        if np.any(den<=0):return
        def bfit(X,B):
            A=X-(np.add.reduceat(X*w[:,None],starts,axis=0)/den[:,None])[ix]
            C=B-(np.add.reduceat(B*w[:,None],starts,axis=0)/den[:,None])[ix]
            gram=A.T@(w[:,None]*A);rhs=A.T@(w[:,None]*C)
            try:b=np.linalg.solve(gram,rhs)
            except np.linalg.LinAlgError:return
            if not np.isfinite(b).all() or np.linalg.cond(gram)>1e12:return
            return b
        bp=bfit(Xp,P);by=bfit(Xy,Y[:,None])
        if bp is None or by is None:return
        pi=np.average(P-Xp@bp,axis=0,weights=w)
        ph=pi+bp[0];pl=pi
        p=np.array([[1-pl.sum(),*pl],[1-ph.sum(),*ph]])
        if (p< -1e-7).any() or (p>1+1e-7).any():return
        b=by.ravel();m=np.array([[0,b[1],b[2]],[b[0],b[0]+b[1]+b[3],b[0]+b[2]+b[4]]])
        return components(p,m)
    # HBSC cluster multiplier bootstrap (strata unavailable); PISA Fay BRR.
    func=raw if mode=='raw' else adjusted
    full=func(w0)
    if full is None:return
    rr=[]
    if reps:
        for j in reps:
            q=func(z[j].to_numpy(float))
            if q is not None:rr.append(q)
        if len(rr)!=len(reps):return
        delta=np.asarray(rr)-full;V=delta.T@delta/20;method='BRR'
    else:
        rng=np.random.default_rng(seed)
        for j in range(120):
            q=func(w0*rng.exponential(size=G)[ix])
            if q is not None:rr.append(q)
        if len(rr)<110:return
        V=np.cov(np.asarray(rr),rowvar=False,ddof=1);method='cluster_multiplier'
    return [(term,method,n,G,float(b),float(np.sqrt(max(0,V[i,i]))),int(count.min()),len(rr)) for i,(term,b) in enumerate(zip(TERMS,full))]
def run(db):
    d,reps,high=a.load(db);rows=[]
    for si,(site,g) in enumerate(d.groupby('site',sort=True)):
        g=a.prepare(g,db,high)
        if len(g)<400:continue
        alt=g.copy();alt['acat']=np.where(alt.x<=2,0,np.where(alt.x>=high+1,2,1))
        for md,h,y in [('main',g,'social'),('raw',g,'social'),('alternate',alt,'social'),('overlap',g,'social'),('main',g,'life')]:
            # use fewer models if no outcome measured
            if y not in h:continue
            r=model(h,y,md,reps,20270102+si)
            if r:rows.extend([[db,str(site),md,y,*x] for x in r])
        print(db,site,len(rows),flush=True)
    R=pd.DataFrame(rows,columns='db site mode outcome term method n clusters beta se mincell replicates'.split())
    R.to_csv(O/f'{db}_site.csv',index=False)
    a.synth(R).to_csv(O/f'{db}_summary.csv',index=False)
    print('DONE',db,len(d),len(R),flush=True)
if __name__=='__main__':
    for db in sys.argv[1:]:run(db)
