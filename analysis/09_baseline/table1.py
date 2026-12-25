# Adapted from the revised table and biomarker summaries.
# The final three rows use a new aggregation wrapper for the archived cutoffs.
from pathlib import Path
from decimal import Decimal as D
import csv,sys
Dpath=Path(sys.argv[1])/'results'
O=Path(sys.argv[2])
O.mkdir(parents=True,exist_ok=True)
def rd(p):
 with open(p,encoding='utf-8-sig') as f:return list(csv.DictReader(f))
ct={r['field']:r for r in rd(Dpath/'baseline232_continuous.csv')}
cat={(r['field'],r['level']):r for r in rd(Dpath/'baseline232_categorical.csv')}
assert rd(Dpath/'baseline232_summary.csv')[0]['n_total']=='232'
tbl=[['Characteristic','n','Mean (SD) or n (%)','Median [IQR]']]
def num(label,k,scale=1):
 r=ct[k];m,s,q1,med,q3=[float(r[i])*scale for i in ['mean','SD','Q1','median','Q3']]
 tbl.append([label,int(r['n']),f'{m:.2f} ({s:.2f})',f'{med:.2f} [{q1:.2f}, {q3:.2f}]'])
def lev(label,k,v='1'):
 r=cat[k,v];tbl.append([label,int(r['nonmissing']),f"{r['n']} ({100*float(r['proportion']):.1f}%)",''])
num('Age at imaging baseline, years','first_dti_age');lev('Female','female');num('Education','educ');lev('APOE ε4 carrier','apoe4_carrier')
for k in ['CN','MCI','Dementia']:lev('Baseline diagnosis: '+k,'baseline_diagnosis_dxsum',k)
for l,k in [('Initial CDR-SB','baseline_cdr_cdrsb'),('Initial ADNI-MEM','baseline_cog_ADNI_MEM'),('DNAm-to-MRI interval, years','first_dti_time_from_dnam_years'),('BAG, years','first_bag'),('FWF','first_fwf_single_shell_b1000')]:num(l,k)
num('PSMD (×10⁻⁴ mm²/s)','first_psmd',10000)
def save(name,rows):
 with open(O/name,'x',encoding='utf-8-sig',newline='') as f:csv.writer(f).writerows(rows)
ks=['amy_pet_centiloids','csf_ab42_ab40_bl','csf_ptau_bl']
def status(v,k):
 if v is None:return 'missing'
 return 'positive' if (v<D('0.133') if k==ka else v>D('23')) else 'negative'

ka=ks[1]
b=rd(Dpath/'restricted'/'baseline232.csv')
assert len(b)==len({r['RID'] for r in b})==232
for k,label in zip(ks,['Amyloid PET positive','CSF Aβ42/40 positive','Elevated CSF p-tau181']):
    vals=[D(r[k]) for r in b if r[k].strip() not in ('NA','','NaN')]
    assert all(x.is_finite() for x in vals)
    count=sum(x>=24 if k==ks[0] else status(x,k)=='positive' for x in vals)
    tbl.append([label,len(vals),f'{count} ({count/len(vals):.1%})',''])
save('Table1.csv',tbl)
