from plot_common import *
from matplotlib.colors import LinearSegmentedColormap
a=canvas(479)
m=pd.read_csv('matrix.csv',index_col=0,float_precision='round_trip')
assert m.shape==(11,11) and list(m.columns)==list(m.index) and np.allclose(m,m.T)
assert np.isfinite(m).all().all() and np.allclose(np.diag(m),1) and (np.abs(m)<=1).all().all()
cm=LinearSegmentedColormap.from_list('correlation',['#234d86','#83b7d5','#fbfaf7','#e39781','#941c33'],N=512)
def rect(x,y,w,h,v):
 a.add_patch(Rectangle((x,y),w,h,fc=cm((v+1)/2),ec='none'))
x0=89;w=33.8
for i,s in enumerate(m.index):
 y=6+(i+.5)*w
 tx(x0-6,y,s,9,i>=8,ink,'right')
 tx(x0+(i+.5)*w,385,s,8.9,i>=8,ink,'right',rotation=45,rotation_mode='anchor')
 for j,v in enumerate(m.iloc[i]):
  x=x0+j*w;rect(x,y-w/2,w,w,v)
  tx(x+w/2,y,f'{v:.2f}'.replace('-','−'),9,False,'white' if abs(v)>.72 else '#151b22')
for i in range(12):
 line(x0+i*w,6,x0+i*w,6+11*w,ink if i==8 else 'white',1.2 if i==8 else .35,zorder=3 if i==8 else 2)
 line(x0,6+i*w,x0+11*w,6+i*w,ink if i==8 else 'white',1.2 if i==8 else .35,zorder=3 if i==8 else 2)
tx(78,454,'Pearson r',9.5,True,ink,'right')
for j in range(256):rect(x0+j*w*11/256,448,w*11/256+.15,11,-1+2*j/255)
for j,v in enumerate(['−1.0','−0.5','0','0.5','1.0']):
 x=x0+j*w*11/4;line(x,459,x,462,ink,.6);tx(x,470,v,8.6)
save(3,600)
