import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.ticker import MaxNLocator
import numpy as np,pandas as pd
from pathlib import Path
target=Path('figures');target.mkdir(exist_ok=True)
blue='#193B59';teal='#00756B';rust='#B4491D';slate='#506479'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8495A2','axes.labelcolor':blue,'xtick.color':slate,'ytick.color':slate,'xtick.labelsize':7,'ytick.labelsize':7,'text.color':blue,'axes.titlecolor':blue})
names={154200:'Skin',190923:'ECHO',201284:'Prostate',96783:'URECA',181143:'Blood',292059:'Nasal'}
def output(fig,j):
    fig.savefig(target/f'Figure{j}.pdf',metadata=dict(CreationDate=None))
    plt.close(fig)
def flow():
    f=plt.figure(figsize=(170/25.4,145/25.4));ax=f.add_axes([0,0,1,1]);ax.axis('off')
    def label(x,y,s,**kw):ax.text(x,y,s,ha='center',va='center',**kw)
    def box(x,y,w,h,title,s,c=blue):
        ax.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.004,rounding_size=.012',lw=.8,edgecolor=c,facecolor=c+'09'))
        label(x+w/2,y+h-.033,title,weight='bold',color=c,fontsize=8.3)
        label(x+w/2,y+(h-.045)/2,s,fontsize=7.8,linespacing=1.39)
    def arrow(x,a,b):ax.annotate('',(x,b),(x,a),arrowprops=dict(arrowstyle='-|>',lw=1,color=slate,shrinkA=1,shrinkB=1))
    box(.018,.805,.46,.175,'Original applications  /  667 pairs','Skin and ECHO as co-primary studies\nProstate as secondary analysis\nURECA added after empty ECHO list')
    box(.52,.805,.46,.175,'Later studies  /  285 pairs','Blood at month 6 vs baseline\nNasal samples at visit 14 vs visit 1\nFour partitions per fixed list',teal)
    for x in [.25,.75]:arrow(x,.80,.752)
    box(.018,.63,.962,.115,'Discovery  /  12 pairs per study','Fit paired counts and retain directional hits. Record empty lists and stop primary scoring for that list.')
    arrow(.5,.624,.578)
    box(.018,.445,.962,.126,'Random partition of the remaining pairs  /  12 pairs per block','Pilot forecast P uses discovery and the first six pairs. Replication fraction Y uses all 12 pairs.\nEach forecast is scored against a different block. Set incomplete blocks aside.')
    for x in [.25,.75]:arrow(x,.44,.39)
    box(.018,.208,.46,.177,'Direct comparison','Evaluate on two blocks.\nUse all remaining blocks for reference.\nAverage over disjoint assignments.')
    box(.52,.208,.46,.177,'Held-out decision check','Estimate the gain on four blocks.\nSet these blocks aside. Test on k blocks\nand reserve at least two for reference.',teal)
    box(.018,.02,.962,.145,'Discovery sensitivity  /  30 additional draws in each original study','Choose eight stored blocks, then draw 12 discovery pairs from their complement.\nRefit discovery and pilots. Reuse the eight validation fits. Patients can recur across draws.',rust)
    output(f,1)
def read(s):
    d=pd.read_csv('results/'+s+'.csv')
    return d.query("alpha==.05 and endpoint=='edgeR'")
def redraw():
    d=read('loss').query("role=='redraw'")
    f,axes=plt.subplots(2,2,figsize=(170/25.4,112/25.4))
    f.subplots_adjust(left=.115,right=.97,bottom=.16,top=.91,hspace=.50,wspace=.32)
    for i,(ax,e) in enumerate(zip(axes.flat,list(names)[:4])):
        a=d[d.study==e]
        ax.set_title('ABCD'[i]+'   '+names[e]+f'    {len(a)}/30 eligible',weight='bold',loc='left',fontsize=9)
        if not len(a):
            ax.axis('off');ax.text(.5,.5,'No eligible lists',transform=ax.transAxes,ha='center');continue
        ax.axhline(0,lw=.75,ls='--',color=slate,zorder=0)
        for mask,col,m in [(a.gain>1e-14,teal,'o'),(a.gain< -1e-14,rust,'v'),(a.gain.abs()<=1e-14,slate,'s')]:
            ax.scatter(a.rows[mask],a.gain[mask]*1000,c=col,s=23,marker=m,alpha=.8,edgecolor='white',linewidth=.35)
        ax.set_xscale('log')
        ax.margins(x=.09,y=.17);ax.yaxis.set_major_locator(MaxNLocator(5))
        if a.gain.abs().max()<1e-14:ax.set_ylim(-.01,.01)
    f.text(.018,.54,'Gain at two blocks  (× 1,000)',rotation=90,ha='center',va='center',weight='bold')
    f.text(.54,.027,'Eligible discovery rows  (log scale)',ha='center',weight='bold')
    output(f,6)
def budget():
    d=read('budget').query("role!='redraw'")
    f,axes=plt.subplots(3,2,figsize=(170/25.4,144/25.4))
    f.subplots_adjust(left=.133,right=.978,bottom=.16,top=.938,hspace=.63,wspace=.37)
    for i,(ax,e) in enumerate(zip(axes.flat,names)):
        sub=d[d.study==e]
        ax.set_title('ABCDEF'[i]+'   '+names[e],weight='bold',loc='left',fontsize=9)
        if not len(sub):
            ax.axis('off');ax.text(.5,.5,'Empty fixed list\nNo gain defined',transform=ax.transAxes,ha='center',color=slate);continue
        a=sub.groupby('k')[['predicted','observed']].mean()*1000
        ax.axhline(0,lw=.8,ls=':',color=slate)
        l1,=ax.plot(a.index,a.predicted,'o--',lw=1.3,ms=4,c=rust)
        l2,=ax.plot(a.index,a.observed,'s-',lw=1.3,ms=3.8,c=teal)
        ax.set_xticks(a.index)
        ax.margins(x=.09,y=.12);ax.yaxis.set_major_locator(MaxNLocator(4))
    f.text(.018,.55,'Mean gain  (× 1,000)',rotation=90,ha='center',va='center',weight='bold')
    f.text(.54,.075,'Evaluation blocks after setting four aside',ha='center',weight='bold')
    f.legend([l1,l2],['Predicted on the first four blocks','Observed on held-out blocks'],loc='lower center',ncol=2,frameon=False)
    output(f,7)
if __name__=='__main__':flow();redraw();budget()

