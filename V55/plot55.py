"""Publication plot from aggregate results. No individual records."""
from pathlib import Path as P
import sys
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd
root=P(sys.argv[1] if len(sys.argv)>1 else 'expected')
out=P(sys.argv[2] if len(sys.argv)>2 else 'Fig8_projection.pdf')
x=pd.read_csv(root/'summary.csv').set_index(['study','method','draws'])
u=pd.read_csv(root/'variation.csv',dtype={'study':str}).set_index(['study','quantile'])
z=pd.read_csv(root/'compression.csv')
ids=['330551','193309','151243','155176','311770']
lab=['ECZTRA 1','GENAD','HS · peri','HS · non','Vitiligo']
ink,sea,red,gray='#173750','#007C76','#B04326','#576F83'
mpl.rcParams.update({'font.size':8.1,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.linewidth':.6,'axes.edgecolor':'#90A7B2','ytick.major.size':0,'xtick.major.size':2,'axes.labelcolor':ink,'text.color':ink,'xtick.color':gray,'ytick.color':ink})
f=plt.figure(figsize=(7.1,6.35))
g=f.add_gridspec(2,2,left=.155,right=.969,top=.898,bottom=.099,hspace=.60,wspace=.39)
for j,c in enumerate(['Main','Gene']):
 for i,m in enumerate(['brier','mae']):
    ax=f.add_subplot(g[j,i]);scale=1 if i==0 else 100
    v=m+'_'+c
    for y,e in zip(range(4,-1,-1),ids):
        dif=lambda n:scale*(x.loc[(e,'Projected',n),m]-x.loc[(e,c,n),m])
        lo,hi=(scale*u.loc[(e,q),v] for q in [.1,.9])
        ax.plot([lo,hi],[y,y],lw=2.1,solid_capstyle='round',color='#A7BBC7',zorder=2)
        ax.plot(dif(24),y,'D',ms=4.4,color=sea,zorder=4)
        ax.plot(dif(1),y,'o',ms=5.3,mfc='none',mew=1.3,mec=red,zorder=5)
    ax.axvline(0,lw=.95,color=ink,zorder=1)
    for k in [.5,2.5]:ax.axhline(k,color='#CEDBE3',lw=.65,zorder=0)
    ax.set_yticks(range(5),lab[::-1] if not i else [])
    ax.set_ylim(-.43,4.43)
    ax.set_xlim([-.195,.195] if i==0 else [-36,38])
    ax.set_xticks([-.15,-.075,0,.075,.15] if not i else [-30,-15,0,15,30])
    if not i:ax.set_xticklabels(['−0.15','−0.075','0','0.075','0.15'])
    ax.set_xlabel(('Brier difference' if not i else 'Absolute error difference (pp)'),labelpad=4)
    ax.set_title('ABCD'[2*j+i]+'   Projected minus '+c,fontsize=9.4,loc='left',weight='bold',color=ink,pad=10)
    if i+j==0:
        ax.plot([],[],'o',mec=red,mew=1.3,ms=5.3,mfc='none',label='First assignment')
        ax.plot([],[],'D',color=sea,ms=4.4,label='Mean of 24')
        ax.plot([],[],lw=2.1,color='#A7BBC7',label='10th to 90th percentile')
        ax.legend(ncol=3,frameon=False,bbox_to_anchor=(-.19,1.29),loc='upper left',borderaxespad=0,columnspacing=1.8,handletextpad=.55)
    else:pass
f.text(.155,.491,'Lower values favor projection. Each line describes repeated assignments in one study.',fontsize=7.9,color=gray)
f.savefig(out,metadata={'CreationDate':None})

