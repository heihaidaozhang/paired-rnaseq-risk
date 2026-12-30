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
from theory.transport import certificate
base=P(sys.argv[2]) if len(sys.argv)>2 else P('../Panel患者信息价值V59/results')
ids=[145091,197056,268958,132195]
nm=['PSORT','ARROW','ESPRIT','GSE132195']
x=frame('contrasts').query("endpoint=='QL'").copy()
x.study=x.study.replace({145092:145091})
t=x.groupby(['study','comparator'])[['brier','rate']].mean()
def values(model):return t.xs(model,level=1).loc[ids].to_numpy()
def style(ax):
    ax.grid(axis='x',color=light,lw=.7);ax.axvline(0,c=slate,lw=.9)
def fig1(simple=False):
    fig,axes=plt.subplots(1,2,figsize=(9.1,3.6 if simple else 4.1),sharey=True)
    for j,ax in enumerate(axes):
        y=np.arange(3,-1,-1)
        for m,shift,c,marker in [('Main',.2,green,'o'),('MainCal',0,blue,'s'),('QLPlus',-.2,red,'D')]:
            if simple and m!='Main':continue
            v=values(m)[:,j]*[1,100][j]
            if simple:
                ax.barh(y,v,.51,color=[green if k>0 else red for k in v])
                for i,k in zip(y,v):ax.text(k+([.0009,.15][j] if k>0 else -.15),i,('%+.4f' if not j else '%+.2f')%k,ha='left' if k>0 else 'right',va='center',fontsize=9)
            else:
                ax.scatter(v,y+shift,c=c,s=34,marker=marker,label=m,zorder=3)
        style(ax);ax.set_yticks(y,nm);ax.set_ylim(-.55,3.55)
        ax.set_title(['Gene probabilities','Fraction of genes called'][j],loc='left')
        ax.set_xlabel(['Brier gain','Rate error gain (percentage points)'][j])
        if simple:ax.set_xlim([(-.002,.067),(-3.4,7.7)][j])
        else:ax.margins(x=.12)
    if simple:
        fig.suptitle('VoomPlus versus Main in four psoriasis skin studies',weight='bold',fontsize=15)
        fig.text(.5,-.04,'Positive values favour VoomPlus. Both errors fell in ARROW alone.',ha='center',fontsize=11)
    else:fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',ncol=3,frameon=False,title='Comparator for VoomPlus')
    fig.subplots_adjust(top=.75,wspace=.13)
    export('Graphical_abstract' if simple else 'Fig1')
fig1();fig1(True)
s=frame('partition').replace({'study':{145092:145091}}).groupby(['study','model'])[['centered','rate_squared']].mean()
delta=s.xs('Main',level=1).loc[ids]-s.xs('VoomPlus',level=1).loc[ids]
fig,axes=plt.subplots(1,2,figsize=(9.3,3.65))
ax=axes[0];y=np.arange(3,-1,-1)
for c,shift,k,label in [(green,.12,'centered','Centred'),(blue,-.12,'rate_squared','Squared rate')]:
    ax.barh(y+shift,delta[k],.21,color=c,label=label)
style(ax);ax.set_yticks(y,nm);ax.set_ylim(-.5,3.5);ax.legend(loc='lower right',fontsize=8.5,frameon=False)
ax.set_title('A   Components of Brier gain',loc='left',fontsize=11)
ax.set_xlabel('Main minus VoomPlus')
ax=axes[1]
for m,c in [('Main',green),('MainCal',blue)]:
    g=values(m)
    rr=np.linspace(0,.3,301)
    vv=[100*certificate(g[:,None,1:],rho=u)['margin'] for u in rr]
    ax.plot(rr*100,vv,color=c,lw=2,label=m)
    r=certificate(g[:,None,1:])['radius']*100
    ax.scatter([r],[0],s=26,c=c,zorder=5)
    ax.annotate('%.1f%%'%r,(r,0),xytext=(4,7),textcoords='offset points',color=c,weight='bold')
ax.axhline(0,c=slate,lw=.9);ax.grid(color=light,lw=.5);ax.set_xlim(0,30);ax.set_ylabel('Worst rate gain (points)')
ax.set_xlabel('Study weight moved (%)');ax.legend(frameon=False,fontsize=9)
ax.set_title('B   Loss of the average advantage',loc='left',fontsize=11)
fig.subplots_adjust(wspace=.37);export('Fig2')
a=frame('transport').query('endpoint=="QL" and scenario=="skin" and controls=="VoomPlus"').set_index('policy')
keys=['pair6','pair12','joint6_1','joint12_1']
fig,axes=plt.subplots(1,2,figsize=(9.1,3.45),sharey=True)
for j,ax in enumerate(axes):
    v=a.loc[keys,['gain_B','gain_A'][j]]*[1,100][j]
    ax.barh(y,v,.54,color=(red,green)[j]);style(ax)
    ax.set_yticks(y,['Two models, 6','Two models, 12','Four models, 6','Four models, 12'])
    ax.set_title(['A   Brier gain','B   Rate error gain (points)'][j],loc='left',fontsize=11)
    ax.set_xlabel('Fixed VoomPlus minus guide rule');ax.locator_params(axis='x',nbins=5)
fig.subplots_adjust(wspace=.09);export('Fig3')
def frame(k):return pd.read_csv(base/(k+'.csv'))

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
