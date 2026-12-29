"""Draw the external comparison from the public tables."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np,pandas as pd,sys
from pathlib import Path
p=Path(sys.argv[1] if len(sys.argv)>1 else 'expected')
d=pd.read_csv(p/'aggregate.csv')
a=d[d.study=='macro3'].set_index(['method','draws'])
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.linewidth':.65,'pdf.fonttype':42,'text.color':'#16314B','axes.labelcolor':'#16314B','axes.edgecolor':'#728899','xtick.color':'#28455B','ytick.color':'#28455B','xtick.major.size':2,'ytick.major.size':0})
navy,teal,red,gold='#183750','#007E79','#B54131','#B77A10'
f=plt.figure(figsize=(7.08,6.48))
g=f.add_gridspec(2,2,left=.17,right=.958,top=.89,bottom=.092,wspace=.37,hspace=.56,height_ratios=[1.28,1])
names=['Frozen','History','Source','Gene','Coherence','Marker','Main','Fusion','Ensemble','Projected']
for j,(col,title,limit) in enumerate([('brier','Gene Brier score',(.125,.28)),('mae','Absolute rate error (pp)',(7,27))]):
    ax=f.add_subplot(g[0,j])
    ax.set_title('AB'[j]+'   '+title,loc='left',fontsize=10,fontweight='bold',pad=10)
    for i,k in enumerate(names[::-1]):
        t=a.loc[k][col].reindex([1,24]).values*(1 if j==0 else 100)
        ax.plot(t,[i,i],color='#9BADB9',lw=1.1)
        ax.plot(t[0],i,'o',color='white',mec=red,mew=1.2,ms=5,zorder=4)
        ax.plot(t[1],i,'D',color=teal,ms=4,zorder=5)
    ax.set_xlim(limit);ax.set_ylim(-.6,len(names)-.4)
    ax.set_yticks(np.arange(len(names)),names[::-1] if not j else [])
    ax.grid(axis='x',color='#E1E8EC',lw=.65);ax.set_axisbelow(True)
    ax.axhline(.5,color='#B6C6D0',linestyle=':',lw=.8)
    if j==0:
        ax.plot([],[],'o',mec=red,mfc='white',mew=1.2,ms=5,label='First assignment')
        ax.plot([],[],'D',color=teal,ms=4,label='Mean of 24 overlapping assignments')
        ax.legend(loc='lower left',bbox_to_anchor=(-.05,1.15),ncol=2,frameon=False)
ax=f.add_subplot(g[1,0])
ax.set_title('C   Same diagnosis, different yields',loc='left',fontsize=9.3,fontweight='bold',pad=11)
for i,s in enumerate(['268958','157194','197056']):
    u=d[(d.draws==24)&(d.study==s)].set_index('method')
    true=u.observed.iloc[0]*100
    ax.plot([true,true],[i-.31,i+.31],color=navy,lw=2.4,label='Observed' if i==0 else '')
    for name,c,dy,marker in [('Gene',teal,.14,'D'),('Main',red,-.14,'o')]:
        est=u.loc[name,'forecast']*100
        ax.plot([true,est],[i+dy]*2,color=c,lw=1)
        ax.plot(est,i+dy,marker,color=c,ms=4,label=name if i==0 else '')
ax.set_yticks(range(3),['ESPRIT\nPsoriasis','TREATgermany\nDermatitis','ARROW\nPsoriasis'])
ax.set_ylim(-.55,3.08);ax.set_xlim(0,100);ax.set_xlabel('Mean replication rate (%)')
ax.legend(ncol=3,frameon=False,fontsize=7.1,handlelength=.8,handletextpad=.3,columnspacing=.7,loc='upper center',borderaxespad=.05)
ax=f.add_subplot(g[1,1])
ax.set_title('D   Known pool composition',loc='left',fontsize=9.3,fontweight='bold',pad=11)
z=pd.read_csv(p/'cost.csv')
ax.plot(z.pairs,z.minimax_mae*100,color=navy,lw=1.65)
ax.axhline(10,ls='--',color='#879EAC',lw=.8)
ax.plot(6,z.minimax_mae[6]*100,'o',color=teal,ms=5)
ax.annotate('6 pairs, 9.33 pp',(6,z.minimax_mae[6]*100),xytext=(8.2,14.6),color=teal,arrowprops=dict(arrowstyle='-',color=teal))
ax.set(xlim=(0,21),ylim=(5,23),xticks=[0,3,6,9,12,15,18,21],yticks=[5,10,15,20],xlabel='Additional diagnoses sampled',ylabel='Minimax absolute error (pp)')
out=Path(sys.argv[2] if len(sys.argv)>2 else 'Fig7_auxiliary.pdf')
f.savefig(out,metadata={'CreationDate':None})
