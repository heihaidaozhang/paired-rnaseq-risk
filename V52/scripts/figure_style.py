"""Publication graphics. All coordinates represent the held-out evaluations or study design."""
import os
from pathlib import Path as P
os.environ['MPLBACKEND']='Agg'
import numpy as np,pandas as pd,matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle,FancyArrowPatch,Circle
from matplotlib.ticker import FuncFormatter,FixedLocator
import sys
out=P('paper/figures')
ink='#172E46';slate='#526577';soft='#DAE2E8';grey='#83939D';faint='#F1F5F7'
cyan='#00746F';teal='#007E80';mint='#C6E9E3';pale='#E6F4F0'
rust='#B54422';salmon='#F1C0A1';gold='#CC8820';violet='#695399';ice='#A3D2D3'
blue='#2D6591';fblue='#E1ECF4'
mpl.rcParams.update({
'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42,'ps.fonttype':42,
'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False,
'axes.labelsize':8,'axes.labelcolor':ink,'axes.titlecolor':ink,'axes.edgecolor':grey,
'axes.linewidth':.65,'xtick.color':slate,'ytick.color':slate,'xtick.labelsize':7.5,
'ytick.labelsize':7.5,'xtick.major.size':0,'ytick.major.size':0,'text.color':ink,
'axes.axisbelow':True,'axes.unicode_minus':True,'lines.solid_capstyle':'round',
'legend.frameon':False,'legend.fontsize':7.3,'savefig.facecolor':'white','mathtext.fontset':'dejavusans'})
W=7.04
def read(k):return pd.read_csv('results/'+k+'.csv',float_precision='round_trip')
def mk(h,w=W):
 f=plt.figure(figsize=(w,h),facecolor='white')
 return f
def tx(o,x,y,s,sz=8,c=ink,b=False,a='left',**kw):
 t=o.text(x,y,s,fontsize=sz,color=c,fontweight='bold' if b else 'normal',ha=a,va='center',**kw)
 return t
def top(f,x,y,l,title):
 tx(f,x,y,l,11,cyan,True)
 tx(f,x+.035,y,title,9,ink,True)
def rule(f,x,y,w,c=soft,l=.75):
 f.add_artist(mpl.lines.Line2D([x,x+w],[y,y],transform=f.transFigure,lw=l,color=c))
def across(ax,y,x0,x1,color,lw=.75,ls='-'):
 ax.plot([x0,x1],[y,y],color=color,lw=lw,ls=ls,clip_on=False)
def bg(f,x,y,w,h,c):
 f.add_artist(Rectangle((x,y),w,h,color=c,ec=None,lw=0,transform=f.transFigure,zorder=-10))
def export(f,name):
 # Keep figure labels at least 7 points after scaling to the supplement's narrower width.
 for label in f.findobj(match=mpl.text.Text):
    if label.get_fontsize()<7.5:label.set_fontsize(7.5)
 out.mkdir(exist_ok=True,parents=True)
 f.savefig(out/(name+'.pdf'),metadata={'Title':name,'Creator':'Matplotlib 3.8.4','CreationDate':None,'ModDate':None})
 f.savefig(out/(name+'.png'),dpi=180)
 if '--tiff' in sys.argv:
    (out/'tiff').mkdir(exist_ok=True)
    f.savefig(out/'tiff'/(name+'.tif'),dpi=600,pil_kwargs={'compression':'tiff_lzw'})
 print(name,'%.2f x %.2f in'%tuple(f.get_size_inches()),flush=True)
 plt.close(f)
def frame(ax,xx=None,yy=None,d='both'):
 if xx is not None:ax.set_xticks(xx)
 if yy is not None:ax.set_yticks(yy)
 ax.grid(axis=d,color=soft,lw=.6)
 ax.spines['bottom'].set_visible(True)
def symbol(f,x,y,m,c,size=5,fill=True):
 f.add_artist(mpl.lines.Line2D([x],[y],transform=f.transFigure,lw=0,marker=m,
   markeredgewidth=.85,mec=c,mfc=c if fill else 'white',ms=size,clip_on=False))
def dash(f,x0,x1,y,c=slate,l=1.3,ls='-'):
 f.add_artist(mpl.lines.Line2D([x0,x1],[y,y],transform=f.transFigure,lw=l,color=c,linestyle=ls))
def fo(s,d=1):
 val=f'{s:+.{d}f}' if s!=0 else f'{0:.{d}f}'
 return val.replace('-','−')
def bar(f,x,y,w,h,c):
 f.add_artist(Rectangle((x,y),w,h,facecolor=c,edgecolor='none',transform=f.transFigure,zorder=1))
def note(f,x,y,s,w=0):
 if w:rule(f,x,y+.04,w)
 tx(f,x,y,s,7.1,slate)
