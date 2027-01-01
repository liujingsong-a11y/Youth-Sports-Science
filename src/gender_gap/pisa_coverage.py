"""Check item coverage before complete-case restrictions and replicate weight availability."""
from pathlib import Path
import pyreadstat as ps
import numpy as np
import pandas as pd
f=next(Path('data/raw/pisa').glob('*.sav'));_,m=ps.read_sav(f,metadataonly=True); reps=[k for k in m.column_names if k.startswith('W_FSTURWT')]
cols=['CNT','CNTSCHID','ST004D01T','MALE','AGE','ESCS','ST294Q05JA','ST295Q05JA','W_FSTUWT']
d,_=ps.read_sav(f,usecols=cols+reps,user_missing=True);assert len(reps)==80
d['validitems']=d.ST294Q05JA.between(1,6)&d.ST295Q05JA.between(1,6)
d['notadmin']=(d.ST294Q05JA==97)|(d.ST295Q05JA==97)
d['validrep']=np.isfinite(d[reps]).all(axis=1)&(d[reps]>=0).all(axis=1)
d['valid_female_male']=d.ST004D01T.isin([1,2]);d['valid_male_other']=d.MALE.isin([0,1])
a=d.groupby('CNT').agg(raw=('validitems','size'),both_items=('validitems','sum'),not_administered=('notadmin','sum'),valid_rep_weights=('validrep','sum'),valid_female_male=('valid_female_male','sum'),valid_male_other=('valid_male_other','sum')).reset_index()
a.to_csv('results/gender_gap/pisa_coverage.csv',index=False)
print(a[['raw','both_items','not_administered','valid_rep_weights']].sum());print(a[a.both_items==0].to_string(index=False))
