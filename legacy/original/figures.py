"""Vector figures, 170 mm wide. Draw from verified machine-readable results."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
import pandas as pd
import numpy as np
from pathlib import Path
mpl.rcParams.update({'pdf.fonttype':42,'font.family':'DejaVu Sans','font.size':8,
                     'axes.spines.right':False,'axes.spines.top':False,
                     'axes.labelcolor':'#172e3a','text.color':'#172e3a',
                     'axes.edgecolor':'#8397a1','axes.linewidth':.65,'xtick.color':'#35515c',
                     'ytick.color':'#35515c','xtick.labelsize':7,'ytick.labelsize':7,
                     'xtick.major.size':3,'ytick.major.size':3})
blue,teal,orange,grey='#1c4e81','#007967','#ac470d','#586d77'
cohorts=[154200,190923,201284,96783]
titles=['Skin','ECHO (fallback)','Prostate','URECA']
W=170/25.4
def lab(a,i):
    a.set_title('abcd'[i]+'   '+titles[i],loc='left',fontsize=9,weight='bold',pad=6)
def export(f,n):
    f.savefig('Figure'+str(n)+'.pdf',metadata={'CreationDate':None,'Creator':'Matplotlib'})
    plt.close(f)
def legend(f,items,y=.98):
    f.legend(handles=[Line2D([],[],lw=1.3,color=c,marker=m,ls=l,ms=4,label=t) for c,m,l,t in items],
             loc='upper center',bbox_to_anchor=(.52,y),frameon=False,ncol=len(items),fontsize=7.5,columnspacing=1.5)
def render():
    effect=pd.read_csv('effects48.csv')
    control=pd.read_csv('boundary48.csv')
    f,ax=plt.subplots(2,2,figsize=(W,5.95),sharex=True,sharey=True)
    f.subplots_adjust(left=.115,right=.97,bottom=.115,top=.876,hspace=.34,wspace=.16)
    for i,(a,e) in enumerate(zip(ax.flat,cohorts)):
        z=np.load('blocks'+str(e)+'.npz')
        x=z['P'].flatten()
        y=z['edgeR'].flatten()
        a.plot([0,1],[0,1],lw=.9,ls='--',color=grey)
        a.scatter(x,y,s=10,color=blue,alpha=.46,lw=0)
        a.scatter(x.mean(),y.mean(),marker='D',color=orange,s=36,edgecolor='white',lw=.65,zorder=5)
        a.set(xlim=(-.035,1.03),ylim=(-.045,1.03),xticks=np.arange(0,1.01,.25),yticks=np.arange(0,1.01,.25))
        a.text(.04,.93,'Zero calls in '+str(sum(y==0))+' / '+str(len(y)),transform=a.transAxes,fontsize=7,va='top',
               bbox=dict(facecolor='white',edgecolor='none',alpha=.85,pad=1))
        lab(a,i)
    f.supxlabel('Forecast from discovery plus six pilot pairs',fontsize=8,y=.043)
    f.supylabel('Fraction replicated in the same 12-pair block',fontsize=8,x=.025)
    legend(f,[(blue,'o','None','Block'),(orange,'D','None','Mean'),(grey,'','--','Equality')],1.0)
    export(f,1)
    f,ax=plt.subplots(2,2,figsize=(W,4.55))
    f.subplots_adjust(left=.12,right=.97,bottom=.15,top=.84,hspace=.6,wspace=.4)
    for i,(a,e) in enumerate(zip(ax.flat,cohorts)):
        b=effect[(effect.study==e)&(effect.method=='signed')]
        z=b[b.endpoint=='edgeR'].iloc[0]
        t=b[b.endpoint=='voom'].iloc[0]
        a.axvline(0,ls='--',lw=.9,color=grey)
        for j,(val,se,c,s) in enumerate([(z.estimate,z.se,blue,'o'),(z.estimate,z.jackSE,orange,'s'),(t.estimate,t.se,teal,'^')]):
            a.errorbar(val*1000,2-j,xerr=1.96*se*1000,fmt=s,color=c,lw=1.25,ms=4,capsize=2.4)
        a.set_ylim(-.6,2.6)
        a.set_yticks([2,1,0],['Product','Deletion','voom'])
        a.xaxis.set_major_locator(MaxNLocator(5))
        lab(a,i)
    legend(f,[(blue,'o','-','edgeR, disjoint products'),(orange,'s','-','edgeR, block deletion'),(teal,'^','-','voom, disjoint products')],1)
    f.supxlabel('Gain over raw at two blocks  (× 1,000)        Positive values favour subtraction',fontsize=8,y=.036)
    export(f,2)
    f,ax=plt.subplots(2,2,figsize=(W,4.9))
    f.subplots_adjust(left=.14,right=.97,top=.84,bottom=.13,hspace=.52,wspace=.31)
    for i,(a,e) in enumerate(zip(ax.flat,cohorts)):
        b=effect[(effect.study==e)&(effect.endpoint=='edgeR')&effect.method.str.startswith('k')]
        k=b.method.str[1:].astype(int).values
        c=control[(control.study==e)&(control.endpoint=='edgeR')&(control.comparator=='half')].sort_values('k')
        assert list(k)==list(c.k)
        a.axhline(0,color=grey,lw=.8)
        a.plot(k,1000*b.estimate,'o-',color=blue,ms=3,lw=1.3)
        a.plot(k,1000*(b.estimate.values-c.signedAdvantage.values),'s--',color=orange,ms=3,lw=1.2)
        a.set_xticks(sorted(set(k[::2])|{k[-1]}))
        a.yaxis.set_major_locator(MaxNLocator(5))
        lab(a,i)
    legend(f,[(blue,'o','-','Full subtraction'),(orange,'s','--','Half subtraction')],1)
    f.supxlabel('Evaluation blocks, each with 12 pairs',fontsize=8,y=.033)
    f.supylabel('Gain over raw (× 1,000)',fontsize=8,x=.015)
    export(f,3)
    v=pd.read_csv('coverage48.csv')
    f,ax=plt.subplots(1,2,figsize=(W,3.36),sharey=True)
    f.subplots_adjust(left=.225,right=.97,bottom=.21,top=.775,wspace=.13)
    for j,(a,metric,title) in enumerate(zip(ax,['invalid','coverage'],['a   Unavailable range','b   Contains true gain'])):
        a.set_title(title,loc='left',fontsize=9,weight='bold',pad=8)
        for i,key in enumerate(['naivePatient','patient','jack','shuffleOnly','disjoint']):
            t=v.loc[v.method==key,metric].values*100
            a.scatter(t,i+np.linspace(-.22,.22,len(t)),color=blue,s=8,alpha=.62,lw=0)
            a.scatter(t.mean(),i,color=orange,marker='D',s=29,edgecolors='white',lw=.6,zorder=4)
        if j:a.axvline(95,color=grey,lw=.9,ls='--',zorder=0)
        a.set_xlim((-.03*50,51) if not j else (33,102))
        a.set_xlabel('Simulations (%)',labelpad=7)
        a.set_yticks(range(5),['Naive patient','Adjusted patient','Block deletion','Shuffle only','Disjoint products'])
        a.tick_params(axis='y',length=0)
        a.grid(axis='y',color='#cdd6db',lw=.55,zorder=0)
        a.set_axisbelow(True)
    legend(f,[(blue,'o','None','Setting'),(orange,'D','None','Mean'),(grey,'','--','95%')],1.0)
    export(f,4)
if __name__=='__main__':
    render()


