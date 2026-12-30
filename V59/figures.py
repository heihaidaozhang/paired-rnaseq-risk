"""Vector figures. All inputs are aggregate tables."""
import sys
from pathlib import Path as P
import numpy as np,pandas as pd,matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import FancyBboxPatch
root=P(sys.argv[1] if len(sys.argv)>1 else 'results');dest=P('paper/figures');dest.mkdir(exist_ok=True,parents=True)
ink='#173952';green='#007F76';red='#B7442B';blue='#5366AB';slate='#617588';light='#DCE5EA'
mpl.rcParams.update({'pdf.fonttype':42,'font.size':10,'axes.titlecolor':ink,'axes.labelcolor':ink,'axes.titleweight':'bold','text.color':ink,'xtick.color':ink,'ytick.color':ink,'axes.axisbelow':True,'axes.spines.right':False,'axes.spines.top':False,'axes.edgecolor':light})
def frame(k):return pd.read_csv(root/(k+'.csv'))
def export(k):
    plt.savefig(dest/(k+'.pdf'),bbox_inches='tight',pad_inches=.1,metadata={'CreationDate':None});plt.close()
names={145091:'PSORT-D',145092:'PSORT-R',197056:'ARROW',268958:'ESPRIT',287022:'ObePso-S'}
def design(ax):
    ax.set(xlim=(0,1),ylim=(0,1));ax.axis('off')
    for i,(x,w,c,t,l) in enumerate([(.012,.245,ink,'6 auxiliary pairs','Build two forecasts'),(.362,.236,blue,'0, 6 or 12 extra pairs','Choose a forecast'),(.713,.27,green,'12 evaluation pairs','Score the same outcome')]):
        ax.add_patch(FancyBboxPatch((x,.25),w,.61,boxstyle='round,pad=0.009,rounding_size=.025',facecolor=c,edgecolor='none'))
        ax.text(x+w/2,.66,t,color='white',ha='center',va='center',weight='bold',fontsize=10.3)
        ax.text(x+w/2,.427,l,color='white',ha='center',va='center',fontsize=9.2)
        if i:ax.annotate('',xy=(x-.02,.55),xytext=(x-.091,.55),arrowprops=dict(arrowstyle='->',color=slate,lw=1.5))
s=frame('policies').query('study==145091 and scope=="mean" and endpoint=="QL"')
def policy(ax,m):
    a=s.query('loss==@m').set_index('rule')
    labels=['Zero extra','6 extra','12 extra']
    x=a.loc[['ProxyMedian','guide6','guide12'],'loss_mean'].to_numpy()*(100 if m=='mae' else 1)
    bars=ax.barh([2,1,0],x,color=[green,blue,slate],height=.53)
    ax.set_yticks([2,1,0],labels);ax.set_xlim(0,max(x)*1.27);ax.set_ylim(-.54,2.55)
    ax.bar_label(bars,fmt='%.2f' if m=='mae' else '%.4f',padding=3,fontsize=10)
    ax.grid(axis='x',color=light,lw=.6);ax.locator_params(axis='x',nbins=4)
    ax.set_title('Brier score' if m=='brier' else 'Absolute rate error (pp)',loc='left',fontsize=11)
fig=plt.figure(figsize=(9,4));gs=fig.add_gridspec(2,2,height_ratios=[.89,1.6],wspace=.5,hspace=.27)
design(fig.add_subplot(gs[0,:]));policy(fig.add_subplot(gs[1,0]),'brier');policy(fig.add_subplot(gs[1,1]),'mae')
fig.suptitle('Choosing a replication forecast in PSORT-D skin',fontsize=15,weight='bold',y=.991)
export('Graphical_abstract')
t=frame('choices').query('assignment<=12 and study==145091 and endpoint=="QL"')
fig=plt.figure(figsize=(9,6.25));gs=fig.add_gridspec(3,2,height_ratios=[.63,1,1],hspace=.62,wspace=.28)
design(fig.add_subplot(gs[0,:]))
for i,rule in enumerate(['guide6','guide12']):
    for j,loss in enumerate(['brier','mae']):
        ax=fig.add_subplot(gs[i+1,j]);w=t[t.loss==loss].pivot(index='assignment',columns='rule',values='value')
        x=(w.ProxyMedian-w[rule]).values*(100 if j else 1);idx=np.arange(1,13)
        ax.axhline(0,c=slate,lw=.9)
        for k,l in zip(idx,x):
            color=green if l>1e-10 else red if l< -1e-10 else slate
            ax.plot([k,k],[0,l],color=color,lw=2);ax.scatter(k,l,s=29,c=color,zorder=4)
        ax.axhline(x.mean(),color=ink,ls='--',lw=1)
        ax.set_xticks(idx);ax.set_xlim(.4,12.6);ax.margins(y=.18);ax.grid(axis='y',color=light,lw=.6)
        ax.set_title('ABCD'[2*i+j]+'   '+rule[5:]+' extra pairs',loc='left',fontsize=11)
        ax.set_ylabel(['Brier gain','Rate error gain (pp)'][j]);ax.locator_params(axis='y',nbins=4)
        if i:ax.set_xlabel('Allocation')
export('Fig1')
g=frame('gain').query('endpoint=="QL" and rule=="guide6" and scope=="mean"')
fig,axes=plt.subplots(2,2,figsize=(9,5.8),sharey=True)
for i,base in enumerate(['Development','ProxyMedian']):
    for j,l in enumerate(['brier','mae']):
        ax=axes[i,j];d=g.query('base==@base and loss==@l').set_index('study').loc[list(names)]
        for shift,k,col,marker in [(0.1,'gain',blue,'o'),(-.1,'best_fixed_gain',red,'D')]:
            y=np.arange(4,-1,-1)+shift;x=d[k].values*(100 if j else 1)
            ax.scatter(x,y,c=col,s=32,marker=marker,zorder=3)
        ax.axvline(0,c=slate,lw=1);ax.axhline(.5,c=slate,ls=':',lw=.7)
        ax.grid(axis='x',color=light,lw=.6);ax.set_yticks(range(4,-1,-1),names.values());ax.set_ylim(-.6,4.6)
        ax.set_title('ABCD'[2*i+j]+'   '+['Development default','Median proxy'][i],loc='left',fontsize=11)
        ax.margins(x=.12);ax.locator_params(axis='x',nbins=5)
        ax.set_xlabel(['Brier gain','Absolute rate error gain (pp)'][j])
fig.text(.14,.955,'●  Gain over the specified default',color=blue,weight='bold')
fig.text(.54,.955,'◆  Gain over the better fixed rule',color=red,weight='bold')
fig.subplots_adjust(wspace=.14,hspace=.52)
export('Fig2')
z=frame('switches').query('endpoint=="QL"')
fig,axes=plt.subplots(1,2,figsize=(9,3.65),sharey=True)
for i,k in enumerate(['both','either']):
    ax=axes[i]
    for shift,method,col,l in [(.17,'Main',slate,'Original'),(-.17,'MainCal',green,'Size calibrated')]:
        a=z[z.model==method].set_index('study').loc[list(names)]
        b=ax.barh(np.arange(4,-1,-1)+shift,a[k],.29,color=col,label=l)
        ax.bar_label(b,padding=3,fontsize=9)
    ax.set_yticks(range(4,-1,-1),names.values());ax.set_xticks(range(0,13,2));ax.set_xlim(0,12)
    ax.grid(axis='x',color=light,lw=.6);ax.set_xlabel('Allocations out of 12')
    ax.set_title(['A   Both losses reverse together','B   At least one loss reverses'][i],loc='left',fontsize=11)
fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',ncol=2,frameon=False);fig.subplots_adjust(top=.76,wspace=.12)
export('Fig3')
bio=frame('association').query('adjusted==0');part=frame('partial')
fig,axes=plt.subplots(1,2,figsize=(9,4.15),sharey=True)
for i,k in enumerate(['epidermal','Tcell']):
    ax=axes[i]
    for h,a,col,m in [(0,bio.query('panel==@k').set_index('study'),green,'o'),(1,part.set_index('study'),blue,'s')]:
        if h and not i:continue
        for j,e in enumerate([*names,132195]):
            if e not in a.index:continue
            x,lo,hi=a.loc[e,['conditional','low','high'] if h else ['rho','lower','upper']]
            y=5-j+(.12 if not h else -.12)
            ax.plot([lo,hi],[y,y],color=col,lw=1.5);ax.scatter(x,y,color=col,marker=m,s=27,zorder=3)
    ax.set_xlim(-.55,1);ax.set_ylim(-.55,5.55);ax.set_yticks(range(5,-1,-1),[*names.values(),'GSE132195'])
    ax.axvline(0,c=slate,lw=.9);ax.grid(axis='x',color=light,lw=.5);ax.axhline(.5,c=slate,ls=':',lw=.7)
    ax.set_title(['A   Epidermal score','B   T-cell score'][i],loc='left',fontsize=11)
    ax.set_xlabel('Rank correlation with agreement')
    if i==0:ax.text(.17,0,'Outside planned set',ha='center',fontsize=9,c=slate)
fig.text(.15,.95,'●  Planned comparison',color=green,weight='bold');fig.text(.53,.95,'■  Post hoc partial correlation',color=blue,weight='bold')
fig.subplots_adjust(top=.824,wspace=.13)
export('Fig4')
