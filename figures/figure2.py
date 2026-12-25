from plot_common import *
a=canvas(352)
data=pd.read_csv('forest.csv',float_precision='round_trip')
assert len(data)==22 and data.q.between(0,1).all() and data.Marker.iloc[:11].tolist()==data.Marker.iloc[11:].tolist()
colors=['#785d93','#4377ad','#218568','#006b81']
for j,(y,x0,x1,lo,hi,ticks) in enumerate([('CDR-SB',89,265,-.11,.28,[-.10,0,.10,.20,.25]),('ADNI-MEM',284,461,-.065,.025,[-.06,-.04,-.02,0,.02])]):
 d=data[data.Outcome==y];assert len(d)==11 and d.low.min()>lo and d.high.max()<hi
 tx(x0-3,12,'AB'[j],12,True);tx((x0+x1)/2,13,y,11,True)
 tx((x0+x1)/2,29,['Higher = faster worsening','Lower = faster decline'][j],9)
 def X(x):return x0+(x-lo)/(hi-lo)*(x1-x0)
 for t in ticks:
  line(X(t),42,X(t),289,'#607080' if t==0 else '#e1e5e8',.85 if t==0 else .55,ls='--' if t==0 else '-')
  tx(X(t),299,('%.2f'%t).replace('-','−') if t else '0',8.1)
 line(x0,289,x1,289,ink)
 for i,r in enumerate(d.itertuples()):
  y0=52+i*21+12*(i>=8);c=colors[max(0,i-7)]
  if j==0:tx(80,y0,r.Marker,8.8,False,ink,'right')
  line(X(r.low),y0,X(r.high),y0,c,1.5)
  a.add_patch(Circle((X(r.beta),y0),3.1,ec=c,fc=c if r.q<.05 else 'white',lw=1.15,zorder=4))
line(6,216,462,216,'#a1abb5',.75)
tx(273,317,'Adjusted annual change per SD higher marker (β and 95% CI)',9.5)
for x,s,c in zip([19,108,160,216,289,375],['DNAm clocks','BAG','FWF','PSMD','FDR q < 0.05','FDR q ≥ 0.05'],colors+[ink,ink]):
 a.add_patch(Circle((x,339),3,ec=c,fc=c if x!=375 else 'white',lw=1))
 tx(x+7,339,s,9,False,ink,'left')
save(2,1200)
