"""Exploratory ATUS WB activity-level contrasts; no individual output."""
import pathlib,zipfile
import numpy as np,pandas as pd
from scipy.stats import norm
def holm(p):
    p=np.asarray(p); idx=np.argsort(p); out=np.empty(len(p)); out[idx]=np.minimum(1,np.maximum.accumulate(p[idx]*np.arange(len(p),0,-1))); return out
D=pathlib.Path('data/raw/atuswb'); O=pathlib.Path('results/sport_type'); O.mkdir(parents=True,exist_ok=True)
K=['TUCASEID','TUACTIVITY_N']
TEAM={130102,130103,130113,130117,130123,130126,130127,130130}
IND={130101,130104,130108,130115,130116,130124,130128,130131,130133,130134,130136}
OUT=['WUHAPPY','WUMEANING','WUSTRESS','WUSAD']
def read(f,cols=None):
    with zipfile.ZipFile(D/f) as z:
        n=next(n for n in z.namelist() if n.lower().endswith('.dat'))
        return pd.read_csv(z.open(n),usecols=cols)
def load(years,tag):
    frames=[]
    for y in years:
        suf='-2021.zip' if y==2021 else f'_{y}.zip'
        a=read('atusact'+suf,K+['TRCODE','TUACTDUR24'])
        a=a[a.TRCODE.between(130100,130199)]
        r=read('atusrost'+suf,['TUCASEID','TERRP','TEAGE','TESEX'])
        r=r[r.TERRP.eq(18)].drop(columns='TERRP')
        resp=read('atusresp'+suf,['TUCASEID','TUYEAR','TUDIARYDAY'])
        who=read('atuswho'+suf,K+['TUWHO_CODE'])
        who=who[who.TUWHO_CODE.gt(0)].groupby(K).TUWHO_CODE.agg(lambda x: int(any(x!=18))).rename('company').reset_index()
        a=a.merge(r,on='TUCASEID',validate='many_to_one').merge(resp,on='TUCASEID',validate='many_to_one').merge(who,on=K,how='left',validate='one_to_one')
        frames.append(a)
    a=pd.concat(frames,ignore_index=True)
    w=read('wbact'+tag)
    d=w.merge(a,on=K,validate='one_to_one')
    d=d[d.TEAGE.between(15,24)].copy()
    d['team']=np.select([d.TRCODE.isin(TEAM),d.TRCODE.isin(IND)],[1.,0.],default=np.nan)
    wt='WUFNACTWT' if years==[2021] else 'WUFNACTWTP'
    d['weight']=d[wt]
    prefix=wt.lower()
    rw=[prefix+f'{i:03}' for i in range(1,161)]
    keys=[x.lower() for x in K]
    keep=[]
    with zipfile.ZipFile(D/('wbawgts'+tag)) as z:
        n=next(n for n in z.namelist() if n.endswith('.dat'))
        for chunk in pd.read_csv(z.open(n),usecols=keys+rw,chunksize=5000):
            chunk=chunk.rename(columns=dict(zip(keys,K)))
            keep.append(chunk.merge(d[K],on=K,validate='one_to_one'))
    d=d.merge(pd.concat(keep),on=K,validate='one_to_one')
    d['male']=d.TESEX.eq(1).astype(int)
    d['weekend']=d.TUDIARYDAY.isin([1,7]).astype(int)
    d['logduration']=np.log(d.TUACTDUR24.clip(lower=1))
    return d,rw
def fit(d,rw,out,model,exposure):
    controls=[] if model=='raw' else ['TEAGE','male','weekend','logduration']
    if model!='raw' and d.TUYEAR.nunique()>1:
        for y in sorted(d.TUYEAR.unique())[1:]:
            d=d.assign(**{f'year{y}':d.TUYEAR.eq(y).astype(int)})
            controls.append(f'year{y}')
    if model=='joint':controls+=['company' if exposure=='team' else 'team']
    cols=[exposure]+controls
    d=d[d[out].between(0,6)&d.weight.gt(0)].dropna(subset=cols+[out]+rw)
    n1=int(d[exposure].eq(1).sum());n0=int(d[exposure].eq(0).sum())
    row=dict(outcome=out,model=model,exposure=exposure,n=len(d),respondents=d.TUCASEID.nunique(),n1=n1,n0=n0)
    if min(n0,n1)<10 or len(d)<30: return row|{'status':'insufficient'}
    if model=='joint' and d.groupby(['team','company']).size().reindex(pd.MultiIndex.from_product([[0,1],[0,1]]),fill_value=0).min()<5:
        return row|{'status':'sparse_joint_cells'}
    X=np.column_stack([np.ones(len(d)),d[cols].to_numpy(float)]); Y=d[out].to_numpy(float)
    def est(w):
        w=w/np.mean(w); root=np.sqrt(w)
        return np.linalg.lstsq(X*root[:,None],Y*root,rcond=None)[0][1] if np.linalg.matrix_rank(X*root[:,None])==X.shape[1] else np.nan
    b=est(d.weight.to_numpy()); reps=np.array([est(d[r].to_numpy()) for r in rw])
    if not np.isfinite(reps).all() or not np.isfinite(b):return row|{'status':'singular_replication'}
    se=np.sqrt(4/160*np.sum((reps-b)**2))
    return row|{'status':'ok','estimate':b,'se':se,'lo':b-1.96*se,'hi':b+1.96*se,'p':2*norm.sf(abs(b/se)) if se>0 else np.nan}
rows=[];audit=[]
for years,tag in [([2010,2012,2013],'_1013.zip'),([2021],'-2021.zip')]:
    d,rw=load(years,tag)
    for age in [17,19,24]:
        a=d[d.TEAGE.le(age)].copy()
        c=a.dropna(subset=['team'])
        audit.append(dict(period=str(years),age_max=age,sport_episodes=len(a),sport_respondents=a.TUCASEID.nunique(),team=int(c.team.eq(1).sum()),individual_capable=int(c.team.eq(0).sum()),company_known=int(a.company.notna().sum()),team_alone=int((c.team.eq(1)&c.company.eq(0)).sum()),team_company=int((c.team.eq(1)&c.company.eq(1)).sum()),individual_alone=int((c.team.eq(0)&c.company.eq(0)).sum()),individual_company=int((c.team.eq(0)&c.company.eq(1)).sum())))
        for exp,sub in [('team',c),('company',a.dropna(subset=['company']))]:
            for mod in ['raw','adjusted','joint']:
                if mod=='joint':sub=sub.dropna(subset=['team','company'])
                for o in OUT:
                    rows.append({'period':str(years),'age_max':age}|fit(sub,rw,o,mod,exp))
res=pd.DataFrame(rows)
res['holm_p']=np.nan
for _,g in res[res.status.eq('ok')].groupby(['period','age_max','exposure','model']):
    res.loc[g.index,'holm_p']=holm(g.p)
res.to_csv(O/'atus_affect_estimates.csv',index=False)
pd.DataFrame(audit).to_csv(O/'atus_affect_audit.csv',index=False)
print(pd.DataFrame(audit).to_string(index=False))
print(res[(res.age_max.eq(17))&res.model.eq('adjusted')].to_string(index=False))
