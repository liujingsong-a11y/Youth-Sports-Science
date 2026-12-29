import pandas as pd,numpy as np,zipfile,sys
def load(y):
 z=zipfile.ZipFile(sys.argv[1]);f=next(n for n in z.namelist() if str(y) in n and n.endswith('.csv'))
 d=pd.read_csv(z.open(f),sep=';',encoding_errors='replace',usecols=lambda k:k in 'countryno cluster weight agecat sex lifesat physact60 timeexe timeexe_1 beenbullied IRRELFAS_LMH'.split(),dtype=str).rename(columns={'timeexe_1':'timeexe'})
 for k in d:d[k]=pd.to_numeric(d[k].str.strip().str.replace(',','.'),errors='raise')
 return d
if __name__=='__main__':
 d=load(2022);print(d.describe().T.to_string());print(d.timeexe.value_counts())
