import gzip, csv, subprocess
import numpy as np
import pandas as pd
from pathlib import Path

def validate(x):
    if np.isnan(x).all(axis=0).any() or np.nanmin(x)<0 or np.nanmax(x)>1:
        raise ValueError('Invalid beta matrix')

def align(ids, columns):
    if list(ids)!=list(columns) or len(set(ids))!=len(ids):
        raise ValueError('GSM mismatch')

if __name__=='__main__':
    subprocess.run(['shasum','-a','256','-c','configs/checksum'],check=True)
    with gzip.open('data/raw/GSE66836_series_matrix.txt.gz','rt') as f:
        meta={}
        for line in f:
            if not line.strip(): continue
            key,*values=next(csv.reader([line],delimiter='\t'))
            if key=='!series_matrix_table_begin': break
            if key in ('!Sample_characteristics_ch1','!Sample_description'):
                key=values[0].split(':')[0]
                values=[v.split(': ',1)[1] for v in values]
            meta[key]=values
        assert meta['!Series_geo_accession']==['GSE66836']
        assert set(meta['!Sample_platform_id'])=={'GPL13534'}
        assert set(meta['!Sample_organism_ch1'])=={'Homo sapiens'}
        ids=meta['!Sample_geo_accession']
        align(ids,next(csv.reader([next(f)],delimiter='\t'))[1:])
        m=pd.DataFrame({k:meta[k] for k in ['gender','tissue','Sentrix_ID','Sentrix_Position','!Sample_title','!Sample_source_name_ch1']}, index=ids)
        assert m.tissue.value_counts().to_dict()=={'Tumor':164,'Normal':19}
        assert (m.tissue.map({'Tumor':'lung adenocarcinoma','Normal':'normal lung'})==m['!Sample_source_name_ch1']).all()
        assert not m.duplicated(['Sentrix_ID','Sentrix_Position']).any()
        print(pd.crosstab(m.gender,m.tissue),flush=True)
        b=pd.read_csv(f,sep='\t',index_col=0,header=None,nrows=456947,na_values=['null'],dtype={i:'float32' for i in range(1,184)})
        assert b.index[-1]=='!series_matrix_table_end'
        b=b.iloc[:-1]
        assert b.shape==(456946,183) and b.index.is_unique
        f.read()
        validate(b.values)
        b.columns=ids
        b.to_pickle('data/processed/beta.pkl')
        m.to_csv('data/processed/samples.csv',index_label='gsm')
        print(b.shape,b.min().min(),b.max().max(),b.isna().sum().sum())
