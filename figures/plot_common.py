import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd,os,io
from matplotlib.patches import Rectangle,Circle,FancyBboxPatch,Polygon
from PIL import Image
from matplotlib import font_manager as fm
if os.getenv('FIGURE_FONTS'):
 for f in ['arial.ttf','arialbd.ttf']:fm.fontManager.addfont(os.path.join(os.getenv('FIGURE_FONTS'),f))
mpl.rcParams.update({'font.family':['Arial','DejaVu Sans'] if os.getenv('FIGURE_FONTS') else 'DejaVu Sans','pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'jgms23','font.size':9})
ink='#20262c';blue='#253f75';light='#eff4fa'
def canvas(h):
 global fig,ax
 fig=plt.figure(figsize=(6.5,h/72));ax=fig.add_axes([0,0,1,1],xlim=(0,468),ylim=(h,0));ax.axis('off')
 return ax
def tx(x,y,s,size=9,b=False,c=ink,ha='center',**kw):return ax.text(x,y,s,ha=ha,va='center',fontsize=size,weight='bold' if b else 'normal',color=c,linespacing=1.17,**kw)
def line(x,y,u,v,c=blue,lw=.8,**kw):ax.plot([x,u],[y,v],lw=lw,c=c,**kw)
def box(x,y,w,h,fc='white',ec='#acbed6',r=4,lw=.7):
 ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle=f'round,pad=0,rounding_size={r}',ec=ec,fc=fc,lw=lw))
def save(i,dpi):
 f='Figure_'+str(i)
 fig.canvas.draw();ren=fig.canvas.get_renderer()
 for t in ax.texts:
  b=t.get_window_extent(ren)
  assert t.get_fontsize()>=8 and b.x0>=0 and b.x1<=fig.bbox.width and b.y0>=0 and b.y1<=fig.bbox.height,t.get_text()
 for ext in ['pdf','svg']:fig.savefig(f+'.'+ext,dpi=600)
 fig.savefig(f+'.png',dpi=dpi)
 im=Image.open(f+'.png').convert('RGB');im.save(f+'.tiff',compression='tiff_lzw',dpi=(dpi,dpi));print(f,im.size)
 plt.close(fig)
