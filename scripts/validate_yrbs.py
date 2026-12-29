"""Validate four national CDC YRBS public-use ASCII files without exporting individual rows.
Usage: python scripts/validate_yrbs.py data/raw > metadata/yrbs_intake_audit.csv
Accepts CDC filenames or YEAR/{national.dat,input.sas}; Python standard library only.
"""
import csv, hashlib, math, re, sys
from pathlib import Path
WAVES={
 2019:(13677,78,81,82,95,25),
 2021:(17232,77,79,80,92,25),
 2023:(20103,76,77,78,97,26),
 2025:(10710,73,74,75,95,26)
}
def locate(root,y,kind):
    name=f'XXH{y}_YRBS_Data.dat' if kind=='dat' else f'{y}XXH-SAS-Input-Program.sas'
    for p in (root/name, root/str(y)/('national.dat' if kind=='dat' else 'input.sas')):
        if p.is_file(): return p
    raise FileNotFoundError(name)
def read(y,root):
    n,pa,pe,team,strength,sad=WAVES[y]
    dat=locate(root,y,'dat').read_bytes()
    sas=locate(root,y,'sas').read_bytes()
    s=sas.decode('latin1')
    # SAS pointer input: @column variable $width. or numeric width.decimals
    block=re.search(r'(?ims)^\s*Input\s*\n(.*?);',s)
    if not block: raise ValueError('Missing pointer INPUT')
    fields={name.upper():(int(pos)-1,int(width)) for pos,name,width in re.findall(r'(?im)^\s*@(\d+)\s+(\w+)\s+\$?(\d+)\.?\d*\s*$',block[1])}
    if len(fields)<100: raise ValueError('Incomplete dictionary')
    labels={k.upper():v for k,v in re.findall(r'(?m)^\s*(\w+)\s*=\s*"([^"]+)"',s)}
    specs=[('pa',pa,range(1,9),lambda x:x>=8,'QNPA7DAY'),('pe',pe,range(1,7),lambda x:x>=2,f'QN{pe}'),('team',team,range(1,5),lambda x:x>=2,f'QN{team}'),('strength',strength,range(1,9),lambda x:x>=4,f'QN{strength}'),('sad',sad,range(1,3),lambda x:x==1,f'QN{sad}')]
    rows=dat.decode('ascii').splitlines()
    assert len(rows)==n, (y,len(rows),n)
    def val(row,k):
        a,w=fields[k];return row[a:a+w].strip()
    def integer(row,k):
        a=val(row,k);return int(a) if a.isdigit() else None
    weights=[float(val(row,'WEIGHT')) for row in rows]
    assert all(math.isfinite(w) and w>0 for w in weights)
    clusters={(val(r,'STRATUM'),val(r,'PSU')) for r in rows}
    assert all(h and p for h,p in clusters)
    strata={h for h,p in clusters}
    assert all(sum(j==h for j,p in clusters)>1 for h in strata)
    complete=0
    counts={k:[0,0.,0.,0,0,0] for k,*_ in specs}
    for row,w in zip(rows,weights):
        ok=True
        for name,q,allowed,positive,qn in specs:
            raw=integer(row,f'Q{q}')
            derived=integer(row,qn)
            a=counts[name]
            if raw in allowed:
                target=positive(raw)
                a[0]+=1; a[1]+=w; a[2]+=w*target
                if derived in (1,2):
                    a[3]+=1; a[4]+=((derived==1)!=target)
                else:a[5]+=1
            else:
                ok=False
        complete+=ok
    out=[]
    for name,q,allowed,positive,qn in specs:
        valid,den,num,paired,mismatch,missing_derived=counts[name]
        out.append(dict(year=y,rows=n,strata=len(strata),design_psus=len(clusters),data_sha256=hashlib.sha256(dat).hexdigest(),sas_sha256=hashlib.sha256(sas).hexdigest(),measure=name,source=f'Q{q}',source_label=labels.get(f'Q{q}',''),official_binary=qn,official_label=labels.get(qn,''),valid_n=valid,weighted_positive_pct=round(100*num/den,4),paired_n=paired,disagree=mismatch,derived_missing_among_valid=missing_derived,complete_all_five=complete))
    return out
if __name__=='__main__':
    assert len(sys.argv)==2
    root=Path(sys.argv[1]); rows=[r for y in WAVES for r in read(y,root)]
    assert all(r['disagree']==0 for r in rows), 'Raw coding and CDC derived binary disagree; inspect before analysis'
    writer=csv.DictWriter(sys.stdout,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
