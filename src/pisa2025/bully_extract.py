import pyreadstat,sys
from pathlib import Path
year=sys.argv[1];R=Path(__file__).resolve().parents[2]/'data/raw'/('pisa'+year)
p=R/('CY08MSP_STU_QQQ.SAV' if year=='2022' else 'CY09_MS_STU_PUF.sav')
if year=='2022':assert p.stat().st_size==2096666903
cols='CNT CNTSTUID CNTSCHID ST004D01T AGE GRADE ESCS ST294Q05JA ST295Q05JA ST016Q01NA ST034Q06TA BELONG ST038Q04NA ST038Q05NA ST038Q07NA ST038Q08NA W_FSTUWT'.split()+[f'W_FSTURWT{i}' for i in range(1,81)]
d,m=pyreadstat.read_sav(p,usecols=cols);assert len(d)==m.number_rows and set(d)==set(cols)
assert not d.duplicated(['CNT','CNTSTUID']).any()
print(year,len(d),d[cols[7:16]].describe().to_string(),flush=True)
for k in cols[7:16]:print(k,m.column_names_to_labels[k],m.variable_value_labels.get(k))
d.to_pickle(R/'bully.pkl')
