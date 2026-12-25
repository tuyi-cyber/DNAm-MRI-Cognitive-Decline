"""Use the frozen one-record-per-person covariate file. Aggregate output only."""
import pandas as pd
import sys
from decimal import Decimal
def audit(path):
 d=pd.read_csv(path,dtype=str)
 if len(d)==234:
  assert d.first_post_dnam_dti_date.notna().equals(d.first_bag.notna())
  d=d.dropna(subset=["first_post_dnam_dti_date"])
 assert len(d)==d.RID.nunique()==232
 s=d.amy_pet_centiloids.dropna().map(Decimal);a=s>=Decimal('24');b=s>=Decimal('24.1')
 return pd.DataFrame([dict(cutoff=k,valid=len(s),missing=len(d)-len(s),positive=int(t.sum()),positive_pct=100*t.mean(),negative=int((~t).sum()),negative_pct=100*(~t).mean(),changed=int((a!=b).sum()),agreement_pct=100*(a==b).mean(),in_gap=int((a&~b).sum()),exact24=int((s==24).sum()),exact24_1=int((s==Decimal('24.1')).sum())) for k,t in [('>=24',a),('>=24.1',b)]])
if __name__=='__main__':audit(sys.argv[1]).to_csv(sys.stdout,index=False)
