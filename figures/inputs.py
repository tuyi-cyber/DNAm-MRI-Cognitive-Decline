"""Run in a private figure directory with authorized primary exports and baseline232.csv."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control
root=Path(sys.argv[1])
cols='horvath2013 hannum dnamphenoage grimage grimage2 dunedinpace skinandblood pcbrainage first_bag first_fwf_single_shell_b1000 first_psmd'.split()
labels=['Horvath','Hannum','DNAm PhenoAge','GrimAge','GrimAge2','DunedinPACE','Skin and Blood','PCBrainAge','BAG','FWF','PSMD']
z=pd.concat([pd.read_csv(root/(k+'_LMM_results.csv'),float_precision='round_trip') for k in ['DNAm_clock','MRI_marker']])
rows=[]
for y,name in [('cdr_cdrsb','CDR-SB'),('cog_ADNI_MEM','ADNI-MEM')]:
 a=z[z.outcome==y].set_index('marker_var').loc[cols]
 assert len(a)==11 and a.index.is_unique and np.isfinite(a[['beta','CI_lower','CI_upper','p_value','q_value']]).all().all()
 assert ((a.CI_lower<=a.beta)&(a.beta<=a.CI_upper)).all()
 q=np.r_[false_discovery_control(a.p_value.iloc[:8]),false_discovery_control(a.p_value.iloc[8:])]
 assert np.allclose(a.q_value,q,rtol=1e-9,atol=0)
 for label,(_,r) in zip(labels,a.iterrows()):
  rows.append([name,label,r.beta,r.CI_lower,r.CI_upper,r.q_value])
d=pd.read_csv(root/'baseline232.csv',float_precision='round_trip')
assert len(d)==d.RID.nunique()
x=d[cols].dropna()
assert len(x)>1 and (x.std()>0).all() and np.isfinite(x).all().all()
x.columns=labels
x.corr().to_csv('matrix.csv',mode='x')
pd.DataFrame(rows,columns='Outcome Marker beta low high q'.split()).to_csv('forest.csv',index=False,mode='x')
