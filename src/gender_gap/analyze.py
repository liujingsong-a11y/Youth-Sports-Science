"""Sex gap in activity: weighted symmetric participation/intensity and Oaxaca decomposition.
Run from repository root. Raw respondent files remain local. Requires pandas numpy scipy pyreadstat.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import pyreadstat as ps
from scipy.stats import t
from scipy.optimize import minimize_scalar
import sys
OUT=Path('results/gender_gap'); OUT.mkdir(parents=True,exist_ok=True)
rows=[]; audits=[]
def mean(x,w): return np.average(x,weights=w,axis=0)
def designvar(infl,g):
    # linearized stratified PSU variance, singleton strata centered at grand PSU mean
    a=pd.DataFrame({'h':g.h.to_numpy(),'u':g.u.to_numpy(),'i':infl}).groupby(['h','u'],sort=False).i.sum().reset_index()
    v=0; grand=a.i.mean()
    for _,s in a.groupby('h'):
        k=len(s); z=s.i.to_numpy()
        v+= k/(k-1)*np.sum((z-z.mean())**2) if k>1 else np.sum((z-grand)**2)
    return v
def run(g,db,site,mode,features,context):
    g=g.reset_index(drop=True); w=g.w.to_numpy(float); s=g.male.to_numpy(bool)
    if min(s.sum(),(~s).sum())<30:return
    y=g.y.to_numpy(float)
    # complete-case same sample for all measures and decompositions
    p1,p0=[mean(y[z]>0,w[z]) for z in [s,~s]]
    if min(p1,p0)<=0:return
    m1,m0=[mean(y[z & (y>0)],w[z & (y>0)]) for z in [s,~s]]
    part=(p1-p0)*(m1+m0)/2; intensity=(m1-m0)*(p1+p0)/2
    vals={'days':y,'any':(y>0).astype(float),'fiveplus':(y>=5).astype(float),'daily':(y==7).astype(float)}
    if db=='PISA':vals={'slots':y,'any':(y>0).astype(float),'before':g.before.to_numpy(float),'after':g.after.to_numpy(float),'both':((g.before>0)&(g.after>0)).astype(float)}
    for key in context: vals[key]=g[key].to_numpy(float)
    X=np.column_stack([np.ones(len(g))]+[g[k].to_numpy(float) for k in features])
    k0=1+len(features)-len(context)
    X0=X[:,:k0]
    def oaxaca(Z):
        a,b=[mean(Z[z],w[z]) for z in [s,~s]]
        c,d=[np.linalg.lstsq(Z[z]*np.sqrt(w[z,None]),y[z]*np.sqrt(w[z]),rcond=None)[0] for z in [s,~s]]
        return (a-b)*(c+d)/2, (a+b)*(c-d)/2
    C,B=oaxaca(X); C0,B0=oaxaca(X0)
    diff=mean(y[s],w[s])-mean(y[~s],w[~s])
    assert np.isclose(diff,part+intensity) and np.isclose(diff,C.sum()+B.sum()) and np.isclose(diff,C0.sum()+B0.sum())
    vals2={'participation_component':part,'frequency_component':intensity,'frequency_minus_participation':intensity-part,'composition_basic':C0.sum(),'composition_full':C.sum(),'coefficient_full':B.sum()}
    for j,k in enumerate(features):vals2['composition_'+k]=C[j+1]
    for k,v in vals.items():
        a,b=[mean(v[z],w[z]) for z in [s,~s]]
        infl=np.where(s,w*(v-a)/w[s].sum(),-w*(v-b)/w[~s].sum())
        var=designvar(infl,g)
        if db=='PISA':
            reps=[k for k in g.columns if k.startswith('W_FSTURWT')]
            if len(reps)==80 and np.isfinite(g[reps].to_numpy()).all():
                R=g[reps].to_numpy(); r=(v[s]@R[s])/R[s].sum(axis=0)-(v[~s]@R[~s])/R[~s].sum(axis=0)
                var=np.sum((r-(a-b))**2)/20
        rows.append([db,site,mode,k,len(g),a,b,a-b,np.sqrt(var)])
    for k,v in vals2.items():rows.append([db,site,mode,k,len(g),np.nan,np.nan,v,np.nan])
    # within sampling cluster fixed effect sex contrast, weighted demeaned
    h=pd.factorize(pd.MultiIndex.from_frame(g[['h','u']]))[0]
    ws=np.bincount(h,weights=w); x=s.astype(float)
    xc=x-(np.bincount(h,weights=w*x)/ws)[h]; yc=y-(np.bincount(h,weights=w*y)/ws)[h]
    if np.dot(w,xc**2)>0:
        est=np.dot(w,xc*yc)/np.dot(w,xc**2)
        infl=w*xc*(yc-est*xc)/np.dot(w,xc**2)
        rows.append([db,site,mode,'within_cluster',len(g),np.nan,np.nan,est,np.sqrt(designvar(infl,g))])
def ok(g,cols,limits):
    g=g.copy(); g[cols]=g[cols].apply(pd.to_numeric,errors="coerce").astype(float)
    mask=np.isfinite(g[cols]).all(axis=1)&(g.w>0)&g.h.notna()&g.u.notna()
    for k,a,b in limits: mask &= g[k].between(a,b)
    return g[mask].copy()
def gshs():
    aliases=dict(zip('de_age de_sex db_hungry pa_days pa_toschool pa_pe'.split(),'q1 q2 q6 q49 q50 q51'.split()))
    cols='q1 q2 q6 q49 q50 q51 weight stratum psu'.split()
    for f in sorted(Path('data/raw/gshs').glob('*.dta')):
        _,m=ps.read_dta(f,metadataonly=True); fix=lambda k:aliases.get(k.lower(),k.lower())
        g,_=ps.read_dta(f,usecols=[k for k in m.column_names if fix(k) in cols]);g.columns=list(map(fix,g.columns))
        g=g.rename(columns={'q1':'age','q2':'sex','q6':'hunger','q49':'y','q50':'travel','q51':'pe','weight':'w','stratum':'h','psu':'u'})
        n=len(g); base=ok(g,['age','sex','y','w'],[('age',3,7),('sex',1,2),('y',1,8)]);base['male']=base.sex==1;base['y']-=1;run(base,'GSHS',f.stem,'minimal',['age'],[])
        g=ok(g,['age','sex','hunger','y','travel','pe','w'],[('age',3,7),('sex',1,2),('hunger',1,5),('y',1,8),('travel',1,8),('pe',1,6)])
        g['male']=g.sex==1;g[['y','pe','travel']]-=1
        audits.append(['GSHS',f.stem,n,len(g)])
        run(g,'GSHS',f.stem,'main',['age','hunger','pe','travel'],['pe','travel'])
        g['pe']=(g.pe>=2).astype(float);g['travel']=(g.travel>=3).astype(float)
        run(g,'GSHS',f.stem,'binary_context',['age','hunger','pe','travel'],['pe','travel'])
def hbsc():
    import zipfile
    f=next(Path('raw').rglob('Allrounds_CSV.zip'))
    with zipfile.ZipFile(f) as z:
        for entry in z.namelist():
            if not entry.lower().endswith('.csv') or not any(str(y) in entry for y in [2018,2022]):continue
            year=2022 if '2022' in entry else 2018; v='timeexe_1' if year==2022 else 'timeexe'
            cols=['countryno','cluster','weight','agecat','sex','physact60',v,'IRRELFAS_LMH']
            with z.open(entry) as stream:
                d=pd.read_csv(stream,sep=';',encoding_errors='replace',usecols=lambda c:c.lower() in [x.lower() for x in cols],dtype=str)
            d.columns=d.columns.str.lower()
            d=d.apply(lambda s:pd.to_numeric(s.str.replace(',','.',regex=False),errors='coerce'))
            d=d.rename(columns={'countryno':'site','cluster':'u','weight':'w','agecat':'age','physact60':'y',v:'vpa','irrelfas_lmh':'fas'})
            d['h']=1
            for site,g in d.groupby('site'):
                n=len(g);base=ok(g,['age','sex','y','w'],[('age',1,3),('sex',1,2),('y',0,7)]);base['male']=base.sex==1;run(base,'HBSC',f'{int(site)}_{year}','minimal',['age'],[])
                g=ok(g,['age','sex','y','vpa','fas','w'],[('age',1,3),('sex',1,2),('y',0,7),('vpa',1,8 if year==2022 else 7),('fas',1,3)])
                g['male']=g.sex==1;g['vpa']=(g.vpa<=(5 if year==2022 else 4)).astype(float)
                key=f'{int(site)}_{year}';audits.append(['HBSC',key,n,len(g)])
                run(g,'HBSC',key,'main',['age','fas','vpa'],['vpa'])
                run(g[g.age==2],'HBSC',key,'age13',['fas','vpa'],['vpa'])
def pisa():
    f=next(Path('data/raw/pisa').glob('*.sav'))
    cols=['CNT','CNTSCHID','ST004D01T','AGE','ESCS','ST294Q05JA','ST295Q05JA','W_FSTUWT']
    _,m=ps.read_sav(f,metadataonly=True); reps=[k for k in m.column_names if k.startswith('W_FSTURWT')]
    d,_=ps.read_sav(f,usecols=cols+reps)
    d=d.rename(columns=dict(zip(cols,['site','u','sex','age','escs','before','after','w'])))
    d['h']=1
    for site,g in d.groupby('site'):
        n=len(g);base=ok(g,['sex','age','before','after','w'],[('sex',1,2),('age',14,17),('before',1,6),('after',1,6)]);base['male']=base.sex==2;base[['before','after']]-=1;base['y']=base.before+base.after;run(base,'PISA',site,'minimal',['age'],[])
        g=ok(g,['sex','age','escs','before','after','w'],[('sex',1,2),('age',14,17),('before',1,6),('after',1,6)])
        g['male']=g.sex==2;g[['before','after']]-=1;g['y']=g.before+g.after
        audits.append(['PISA',site,n,len(g)])
        run(g,'PISA',site,'main',['age','escs'],[])
        g[['before','after']]=(g[['before','after']]>0).astype(float);g['y']=g.before+g.after
        run(g,'PISA',site,'binary_slots',['age','escs'],[])
def summarize(r):
    out=[]
    for (db,mode,metric),g in r.groupby(['db','mode','metric']):
        # primary HBSC separate waves, avoiding treating same countries as independent
        groups=[(mode,g)] if db!='HBSC' else [(mode+'_'+yr,g[g.site.str.endswith(yr)]) for yr in ['2018','2022']]
        if db=='GSHS':groups.append((mode+'_national',g[~g.site.str.startswith(('Rodrigues','Wallis'))]))
        for label,a in groups:
            x=a.est.to_numpy(); n=len(x)
            if n<3:continue
            mu=x.mean(); se=x.std(ddof=1)/np.sqrt(n);q=t.ppf(.975,n-1);lo,hi=mu-q*se,mu+q*se
            loo=(x.sum()-x)/(n-1)
            re=tau=rlo=rhi=np.nan
            if a.se.notna().all():
                v=np.maximum(a.se.to_numpy()**2,1e-12)
                def objective(tau2):
                    w=1/(v+tau2); b=np.sum(w*x)/w.sum()
                    return .5*(np.log(v+tau2).sum()+np.log(w.sum())+np.sum(w*(x-b)**2))
                tau2=minimize_scalar(objective,bounds=(0,max(1e-8,10*x.var()+v.max())),method='bounded',options={'xatol':1e-12}).x
                w=1/(v+tau2);re=np.dot(w,x)/w.sum();tau=np.sqrt(tau2)
                h=q*np.sqrt(max(1,np.sum(w*(x-re)**2)/(n-1))/w.sum());rlo,rhi=re-h,re+h
            out.append([db,label,metric,n,a.n.sum(),mu,lo,hi,(x>0).sum(),loo.min(),loo.max(),re,rlo,rhi,tau])
    return pd.DataFrame(out,columns='db mode metric systems n equal lo hi positive loo_min loo_max re re_lo re_hi tau'.split())
if __name__=='__main__':
    for name in sys.argv[1:] or ['gshs','hbsc','pisa']:globals()[name]()
    r=pd.DataFrame(rows,columns='db site mode metric n male female est se'.split())
    for db,g in r.groupby('db'):
        g.to_csv(OUT/f'{db.lower()}_site.csv',index=False)
        summarize(g).to_csv(OUT/f'{db.lower()}_summary.csv',index=False)
    pd.DataFrame(audits,columns=['db','site','raw','complete']).to_csv(OUT/('audit_'+'_'.join(sys.argv[1:])+'.csv'),index=False)
