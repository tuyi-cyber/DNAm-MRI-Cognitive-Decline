import pandas as pd
import numpy as np,os,hashlib
from pathlib import Path
T='CD8T CD4T NK Bcell Mono Neu'.split()
V='horvath2013 hannum dnamphenoage grimage grimage2 dunedinpace skinandblood pcbrainage'.split()
if __name__=='__main__':
 os.chdir('cells')
 a=pd.read_csv('mapping.csv')
 q=[]
 for tag in ['pilot']+['g%02d'%i for i in range(1,13)]:
  d=pd.read_csv(tag+'/out.csv')
  assert d.id.tolist()==Path(tag+'.txt').read_text().splitlines()
  q.append(d.assign(batch=tag))
 q=pd.concat(q)
 assert len(a)==len(q)==232 and a.RID.is_unique and set(q.id)==set(a.barcode)
 x=a.merge(q,left_on='barcode',right_on='id',validate='1:1')
 assert x.crosscheck.all() and (x['rank']==6).all() and (x.idol==450).all() and (x.maxdiff==0).all() and (x.KKT<np.sqrt(np.finfo(float).eps)).all()
 assert np.isfinite(x[T].values).all() and np.allclose(x[T].sum(axis=1),x.solver_sum,atol=1e-12,rtol=0)
 assert (x.verdict!='FAIL').all() and (x.loc[x.verdict=='REVIEW','active']==0).all()
 assert (x.dnam_barcode==x.id).all() and (x.DateDrawn==x.dnam_date).all()
 assert (x.expected_red==x.id+'_Red.idat').all() and (x.expected_green==x.id+'_Grn.idat').all()
 x.IDAT_status='read both'
 for k in ['red','green']:
  x[k+'_sha256']=[hashlib.sha256((Path(os.environ['IDAT'])/f).read_bytes()).hexdigest() for f in x['expected_'+k]]
  for _,r in x[x.batch=='pilot'].iterrows():assert hashlib.sha256((Path(os.environ['RUN'])/'pilot4'/r['expected_'+k]).read_bytes()).hexdigest()==r[k+'_sha256']
 x['include']=(x.detect&(x.verdict!='FAIL')).astype(int)
 x['strict']=(x.detect&(x.verdict=='PASS')).astype(int)
 x['decision']=np.select([~x.detect,x.verdict=='REVIEW'],['excluded','retained with QC sensitivity'],'pass')
 print(x.groupby(['verdict','detect','failed_idol']).size())
 print(x.loc[(x.verdict!='PASS')|~x.detect,['batch','solver_sum','failed','failed_idol','res','active','KKT']])
 cols=['RID','barcode','DateDrawn','batch']
 x[cols+V+list(q.columns.drop('batch'))+['include','strict','decision']].to_csv('master.csv',index=False)
