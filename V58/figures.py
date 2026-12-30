"""Generate the article figures directly from the machine-readable tables."""
from pathlib import Path
import sys
import numpy as np,pandas as pd,matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
out=Path('paper/figures');out.mkdir(exist_ok=True,parents=True)
ink='#1B344C';teal='#007974';rust='#BB471D';blue='#455FA6';grey='#566C80'
mpl.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.titleweight':'bold','axes.titlecolor':ink,'axes.labelcolor':ink,'axes.edgecolor':'#B2C2C9','xtick.color':ink,'ytick.color':ink,'text.color':ink,'axes.axisbelow':True})
def table(f):return pd.concat([pd.read_csv(root/k/(f+'.csv')) for k in ['results','additional']],ignore_index=True)
def export(n):
    plt.savefig(out/(n+'.pdf'),bbox_inches='tight',pad_inches=.16,metadata={'CreationDate':None})
    plt.close()
names={197056:'ARROW',268958:'ESPRIT',145092:'PSORT-R',287022:'ObePso-S'}
data=table('summary').query('endpoint=="QL"')
def contrast(ax,key,scope):
    for i,e in enumerate(names):
        for k,shift,c,style in [('Main',.13,grey,'o'),('MainCal',-.13,teal,'s')]:
            rec=data.query('model==@k and study==@e and scope==@scope').iloc[0]
            x=np.array([rec[key+'6'],rec[key+'12']])*(100 if key=='da' else 1)
            y=3-i+shift
            ax.plot(x,[y,y],color=c,linewidth=1.6)
            ax.scatter(x,[y,y],marker=style,edgecolor=c,facecolor=['white',c],s=44,linewidth=1.45,zorder=3)
    ax.set_yticks(range(4),list(names.values())[::-1])
    ax.set_ylim(-.52,3.52);ax.axhline(.5,color='#BDCDD3',ls=':');ax.axvline(0,color=ink,lw=.9)
    ax.grid(axis='x',color='#E3EAEF');ax.margins(x=.13)
fig,axes=plt.subplots(2,2,figsize=(9.1,5.9),sharex='col',sharey=True)
for i,scope in enumerate(['first','repeat']):
    for j,k in enumerate(['db','da']):
        ax=axes[i,j];contrast(ax,k,scope)
        ax.set_title('ABCD'[2*i+j]+'   '+['First assignment','Mean of 12 assignments'][i],loc='left',fontsize=11)
        if i:ax.set_xlabel(['Brier difference','Absolute rate error difference (pp)'][j])
fig.text(.125,.963,'●  Original',color=grey,weight='bold')
fig.text(.32,.963,'■  Size calibrated',color=teal,weight='bold')
fig.text(.61,.963,'Open = 6 pairs     Filled = 12 pairs')
fig.subplots_adjust(wspace=.1,hspace=.33,top=.88)
export('Fig1')
curves=table('curves')
fig,axes=plt.subplots(2,2,figsize=(9,6),sharex=True,sharey=True)
for i,(e,name) in enumerate(names.items()):
    ax=axes.flat[i]
    q=curves[curves.study==e]
    for k,col,c,marker,label in [('Gene','observed',ink,'o','Called'),('GeneSize','forecast',blue,'s','Gene'),('MainSize','forecast',rust,'^','Main')]:
        a=q[q.model==k].sort_values('m')
        ax.plot(a.m,100*a[col],color=c,marker=marker,ms=4.5,label=label)
    ax.set_title('ABCD'[i]+'   '+name,loc='left',fontsize=11)
    ax.set_xticks([4,8,12,16,20,24,32]);ax.axvspan(12,32,fc='#F1F4F6',zorder=-2)
    ax.set(xlim=(3,33),ylim=(-3,103));ax.grid(axis='y',color='#D7E1E6')
    if i%2==0:ax.set_ylabel('Fraction of genes (%)')
    if i>=2:ax.set_xlabel('Validation pairs')
fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper center',ncol=3,frameon=False)
fig.subplots_adjust(wspace=.12,hspace=.33)
export('Fig2')
g=pd.read_csv(root/'additional/guide.csv')
fig,axes=plt.subplots(2,2,figsize=(8.8,5.6),sharex=True,sharey=False)
for i,e in enumerate([145092,287022]):
    for j,loss in enumerate(['brier','mae']):
        ax=axes[i,j]
        for h,(k,c) in enumerate(zip(['development','guide6','guide12'],[grey,blue,teal])):
            q=g.query('study==@e and loss==@loss and rule==@k').sort_values('assignment')
            y=q.regret.values*(100 if j else 1)
            ax.scatter(h+np.linspace(-.16,.16,12),y,color=c,alpha=.73,s=22,edgecolor='white',lw=.35)
            ax.plot([h-.24,h+.24],[y.mean()]*2,color=ink,lw=2)
        ax.grid(axis='y',color='#E1E9ED')
        ax.set_title('ABCD'[2*i+j]+'   '+names[e],loc='left',fontsize=11)
        ax.set_ylabel(['Excess Brier score','Excess rate error (pp)'][j])
        ax.set_xticks([0,1,2],['No guide','6 pairs','12 pairs'])
fig.subplots_adjust(wspace=.32,hspace=.35)
export('Fig3')
z=table('information')
fig,axes=plt.subplots(1,2,figsize=(9.1,3.4))
for i,(y,lab) in enumerate([('wrong','Missed minimum (%)'),('certified','Certified minimum (%)')]):
    ax=axes[i]
    for a,c,m,label in [(z[~z.study.isin([145092,287022])],ink,'o','Historical'),(z[z.study==145092],blue,'s','PSORT-R'),(z[z.study==287022],rust,'^','ObePso-S')]:
        v=a.groupby('directions')[y].mean()*100
        ax.plot(v.index,v,marker=m,color=c,label=label)
    ax.set_title('AB'[i]+'   '+lab,loc='left',fontsize=11)
    ax.set_xticks(v.index);ax.set_xlabel('Signed summaries beyond the count')
    ax.set_ylim(-4,104);ax.grid(axis='y',color='#DBE3E9')
fig.legend(*axes[0].get_legend_handles_labels(),loc='upper center',ncol=3,frameon=False)
fig.subplots_adjust(top=.73,wspace=.22)
export('Fig4')
fig,ax=plt.subplots(figsize=(8,3.5))
contrast(ax,'da','repeat')
ax.set_xlabel('Main minus Gene in absolute rate error (percentage points)')
ax.set_title('Does the preferred replication forecast change with panel size?',fontsize=13,loc='left',pad=34)
ax.text(0,1.05,'●  Original',color=grey,transform=ax.transAxes,weight='bold')
ax.text(.24,1.05,'■  Size calibrated',color=teal,transform=ax.transAxes,weight='bold')
ax.text(.58,1.05,'Open = 6 pairs     Filled = 12 pairs',transform=ax.transAxes)
export('Graphical_abstract')
