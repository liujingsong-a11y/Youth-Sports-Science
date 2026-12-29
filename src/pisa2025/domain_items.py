from pathlib import Path
import pyreadstat,sys
yr=sys.argv[1];R=Path(__file__).resolve().parents[2]/'data/raw'/('pisa'+yr)
p=R/('CY08MSP_STU_QQQ.SAV' if yr=='2022' else 'CY09_MS_STU_PUF.sav')
cols=['CNT','CNTSTUID']+[f'ST034Q0{i}TA' for i in range(1,7)]
d,m=pyreadstat.read_sav(p,usecols=cols)
assert set(cols)==set(d) and not d.duplicated(cols[:2]).any()
for k in cols[2:]:print(k,m.column_names_to_labels[k],str(m.variable_value_labels[k])[:110])
d.to_pickle(R/'domain_items.pkl')
