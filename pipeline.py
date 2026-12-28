"""Local intake and independent weighted descriptive analysis."""
from pathlib import Path
import datetime, hashlib, json, subprocess, re, sys
import pandas as pd
import numpy as np

root = Path(__file__).resolve().parent
raw = root/'data/raw'
raw.mkdir(parents=True, exist_ok=True)
(root/'logs').mkdir(exist_ok=True)
years = (2019, 2021, 2023, 2025)

def download():
    failures = 0
    for y in years:
        for name in [f'XXH{y}_YRBS_Data.dat', f'{y}XXH-SAS-Input-Program.sas']:
            url = f'https://www.cdc.gov/yrbs/files/{y}/{name}'
            tmp = raw/(name+'.part')
            record = dict(time=datetime.datetime.now(datetime.timezone.utc).isoformat(), url=url)
            try:
                subprocess.run(['curl','-fsSL','--proto','=https','--max-time','180','-o',str(tmp),url],
                               check=True,capture_output=True)
                b = tmp.read_bytes()
                if b.lstrip().startswith(b'<') or (name.endswith('.dat') and len(b.splitlines())<1000) or (name.endswith('.sas') and b'input' not in b.lower()):
                    raise ValueError('unexpected content')
                tmp.replace(raw/name)
                record.update(status='saved',size=len(b),sha256=hashlib.sha256(b).hexdigest())
            except (OSError,ValueError,subprocess.CalledProcessError) as exc:
                failures += 1
                record.update(status='failed',error=str(exc) if not hasattr(exc,'returncode') else f'curl exit {exc.returncode}')
            finally:
                tmp.unlink(missing_ok=True)
                with (root/'logs/download.jsonl').open('a') as f:
                    print(json.dumps(record),file=f)
    return failures

def layout(sas):
    block = re.search(r'(?is)\binput\s+([^;]+);',sas)
    if not block:
        raise ValueError('Missing SAS INPUT')
    fields={}
    for line in block[1].splitlines():
        m=re.fullmatch(r'\s*(\w+)\s+\$?\s*(\d+)(?:\s*-\s*(\d+))?(?:\.\d+)?\s*',line)
        if m:
            key,a,b=m.groups()
            fields[key.lower()]=(int(a)-1,int(b or a))
        elif line.strip():
            raise ValueError('Review SAS layout: '+line)
    return fields

def decode(frame, mapping):
    out={}
    for key, spec in mapping.items():
        s=frame[spec['column']].astype('string').str.strip().str.replace(r'\.0+$','',regex=True)
        if 'codes' in spec:
            unknown=set(s.dropna())-set(spec['codes'])
            if unknown:
                raise ValueError('Unmapped codes for '+key)
            s=s.map(spec['codes'])
        out[key]=pd.to_numeric(s,errors='raise')
    return pd.DataFrame(out)

def describe(df):
    d=df[['active_days','weight']].dropna().astype(float)
    if d.empty or not d.active_days.isin(range(8)).all() or not (np.isfinite(d.weight)&(d.weight>0)).all():
        raise ValueError('Check coding or weights')
    return dict(n=len(d),mean_days=np.average(d.active_days,weights=d.weight),
                daily_pct=100*np.average(d.active_days==7,weights=d.weight))

def analyze(path):
    path=Path(path).resolve()
    if raw not in path.parents:
        raise ValueError('Use data/raw only')
    if path.suffix=='.dat':
        y=int(path.name[3:7])
        fields=layout((raw/f'{y}XXH-SAS-Input-Program.sas').read_text(encoding='latin1'))
        frame=pd.read_fwf(path,colspecs=list(fields.values()),names=list(fields),dtype=str)
    elif path.suffix=='.sav':
        frame=pd.read_spss(path,convert_categoricals=False)
    elif path.suffix=='.dta':
        frame=pd.read_stata(path,convert_categoricals=False)
    else:
        frame=pd.read_csv(path,dtype=str)
    path.with_suffix('.columns.txt').write_text('\n'.join(frame.columns))
    mapping=json.loads(path.with_suffix('.json').read_text())
    print(path.name,describe(decode(frame,mapping)))

if __name__=='__main__':
    if sys.argv[1:]==['download']:
        sys.exit(download())
    for p in sys.argv[1:]:
        analyze(p)
