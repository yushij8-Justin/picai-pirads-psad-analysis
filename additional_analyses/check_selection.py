"""Independent check of the three post hoc aggregate tables. Run after obtaining the locked marksheet."""
import csv
from pathlib import Path
import os
from decimal import Decimal as D, ROUND_HALF_UP
import pandas as pd
import numpy as np
import hashlib
import json
from collections import Counter
A=Path(__file__).resolve().parent
P=A.parent
def read(s):
    with (A/'results'/f'selection_{s}.csv').open() as f:
        return list(csv.DictReader(f))
m=json.loads((P/'03_data/manifest.json').read_text())
src=P/m['local_path']
assert hashlib.sha256(src.read_bytes()).hexdigest()==m['sha256']
assert hashlib.sha256((P/'02_design/sap.md').read_bytes()).hexdigest()==m['sap_sha256']
cols=['patient_id','study_id','mri_date','center','histopath_type','patient_age','psa','prostate_volume','lesion_PIRADS']
a=pd.read_csv(src,usecols=cols,dtype={'patient_id':str,'study_id':str})
a['sampled']=a.histopath_type.notna()
assert set(a.histopath_type.dropna())=={'MRBx','SysBx','SysBx+MRBx','RP'}
a['age']=a.patient_age
a['volume']=a.prostate_volume
a['density']=a.psa/a.volume
tokens=a.lesion_PIRADS.str.split(',').explode().str.strip()
a['score']=pd.to_numeric(tokens,errors='coerce').groupby(level=0).max()
assert a.score.between(1,5).all() and a.mri_date.notna().all()
assert a.study_id.is_unique and a.patient_id.notna().all()
assert a.groupby('patient_id').center.nunique().max()==1
b=a.sort_values(['mri_date','study_id']).drop_duplicates('patient_id')
assert set(b.study_id)==set(a.sort_values('study_id').drop_duplicates('patient_id').study_id)
assert len(b)==1476 and sum(b.sampled)==1014
def percent(k,n):
    return str((D(int(k))*100/int(n)).quantize(D('.1'),rounding=ROUND_HALF_UP)) if n else ''
def cut(d):
    g=a if d.get('unit','examination')=='examination' else b
    return g if d['center']=='All' else g.loc[g.center.eq(d['center'])]
for r in read('overlap'):
    g=cut(r)
    assert len(g)==int(r['exams'])
    sizes=g.patient_id.value_counts()
    assert len(sizes)==int(r['patients'])
    assert (sizes>1).sum()==int(r['multiple_exams'])
    assert len(g)-len(sizes)==int(r['excess_exams'])
    assert (g.groupby('patient_id').sampled.nunique()==2).sum()==int(r['in_both_groups'])
    assert g[g.sampled].patient_id.nunique()==int(r['with_record'])
    assert g[~g.sampled].patient_id.nunique()==int(r['without_record'])
for r in read('baseline'):
    g=cut(r)
    g=g[g.sampled.eq(r['tissue_record']=='yes')]
    assert len(g)==int(r['n']) and g.patient_id.nunique()==int(r['distinct_patients'])
    for var in ['age','psa','volume','density']:
        vals=g[var].dropna()
        assert int(r[var+'_available'])==len(vals)
        assert int(r[var+'_missing'])==len(g)-len(vals)
        for col,q in zip(['q1','median','q3'],[.25,.50,.75]):
            got=r[var+'_'+col]
            if len(vals)==0:
                assert got==''
            else:
                approx=np.quantile(vals,q,method='linear')
                expected=D(str(float(np.round(approx,10)))).quantize(D('.001' if var=='density' else '.1'),rounding=ROUND_HALF_UP)
                assert D(got)==expected,(var,col,got,expected)
    for grades in [[1],[2],[3],[4],[5],[1,2],[3,4,5]]:
        prefix='pirads_'+'_'.join(map(str,[grades[0],grades[-1]] if len(grades)>1 else grades))
        count=g.score.isin(grades).sum()
        assert int(r[prefix+'_n'])==count and r[prefix+'_percent']==percent(count,len(g))
for r in read('coverage'):
    g=cut(r)
    x=g if r['pirads']=='all' else g[g.score.le(2)] if r['pirads']=='1-2' else g[g.score.ge(3)]
    assert len(x)==int(r['total']) and x.sampled.sum()==int(r['recorded']) and (~x.sampled).sum()==int(r['no_record'])
    assert r['recorded_percent']==percent(x.sampled.sum(),len(x))
    assert r['score_share_all_percent']==percent(len(x),len(g))
    assert r['score_share_recorded_percent']==percent(x.sampled.sum(),g.sampled.sum())
assert len(read('overlap'))==4 and len(read('baseline'))==16 and len(read('coverage'))==24
assert (a.loc[a.sampled,'volume'].isna() & a.loc[a.sampled,'psa'].isna()).sum()==4
assert sum(a.sampled & a.psa.notna() & a.volume.isna())==17
assert sum(a.sampled & a.psa.notna() & a.volume.notna())==997
assert sum(b.sampled & b.psa.notna() & b.volume.notna())==980
assert a.loc[~a.sampled,'score'].max()==2 and b.loc[~b.sampled,'score'].max()==2
print('Selection checks passed. All baseline, coverage and repeat counts match independent tabulation.')
