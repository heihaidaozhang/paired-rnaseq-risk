"""Vector comparison of margins under allocation dependence and study shifts.

    python code/figure.py results paper/figures/Figure5.pdf
"""
import csv
from pathlib import Path
import sys
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D


def read(path):
    with path.open(encoding='utf8', newline='') as f:
        return list(csv.DictReader(f))


def make(folder, output):
    colors = dict(ink='#173952',teal='#007F76',sky='#5366AB',slate='#51697B',grid='#DCE5EA')
    ink,teal,sky,slate,grid = colors.values()
    mpl.rcParams.update({'pdf.fonttype':42, 'font.family':'DejaVu Sans',
                         'font.size':10, 'axes.labelcolor':ink, 'text.color':ink,
                         'ytick.color':ink, 'xtick.color':slate, 'axes.edgecolor':grid,
                         'axes.axisbelow':True, 'axes.spines.right':False, 'axes.spines.top':False})
    couplings = {r['comparator']:r for r in read(folder/'coupling.csv') if r['endpoint']=='QL'}
    tail = sorted((100*float(r['rho']),100*float(r['frac_both']))
                  for r in read(folder/'allocations.csv')
                  if r['endpoint']=='QL' and r['omit']=='none' and r['comparator']=='All')
    assert len(tail)==4 and abs(float(couplings['All']['frac_both'])*100-tail[0][1])<1e-10
    fig, (a,b) = plt.subplots(1,2,figsize=(10.4,4.45),gridspec_kw={'width_ratios':[1.17,1]})
    fig.subplots_adjust(left=.108,right=.985,top=.754,bottom=.226,wspace=.35)
    labels=['Main','MainCal','QLPlus','All three']
    for i,(ax,title,subtitle) in enumerate([
            (a,'Dependence across allocations','Uniform marginals in five applications'),
            (b,'Changes in study weights','All three comparators, independent allocations')]):
        x=ax.get_position().x0
        fig.text(x,.937,'AB'[i],va='center',ha='left',weight='bold',size=12,color=teal)
        fig.text(x+.025,.937,title,va='center',ha='left',weight='bold',size=12.3)
        fig.text(x,.852,subtitle,va='center',ha='left',size=9.5,color=slate)
        ax.tick_params(axis='both',length=0,pad=6)
    a.set_xlim(-2,102)
    a.set_ylim(-.55,3.58)
    a.spines['left'].set_visible(False)
    a.set_yticks([3,2,1,0],labels,fontsize=10.5)
    a.get_yticklabels()[-1].set_weight('bold')
    a.set_xticks([0,25,50,75,100])
    a.grid(axis='x',color=grid,lw=.75)
    a.axhspan(-.51,.51,color='#F0F7F7',zorder=-2)
    for y,c in zip([3,2,1,0],['Main','MainCal','QLPlus','All']):
        row=couplings[c]
        lo,hi,mid=[100*float(row[k]) for k in ('lower','upper','frac_both')]
        a.plot([lo,hi],[y,y],color=sky,marker='|',ms=9,mew=1.55,lw=2.15)
        a.scatter(mid,y,s=62,c=teal,zorder=4,edgecolor='white',lw=1.1)
        a.annotate(f'{mid:.2f}%',(mid,y),xytext=(0,7),ha='center',va='bottom',
                   textcoords='offset points',size=9.1,weight='bold',color=teal)
        for x,ha in [(lo,'left'),(hi,'right')]:
            text=f'{x:.2f}'.rstrip('0').rstrip('.')+'%'
            a.annotate(text,(x,y),xytext=(0,-6),ha=ha,va='top',
                       textcoords='offset points',size=8.5,color=sky)
    a.set_xlabel('Both errors lower (%)',labelpad=7)
    x,y=zip(*tail)
    b.set_xlim(-1.3,11.3)
    b.set_ylim(0,12)
    b.set_yticks([0,3,6,9,12])
    b.set_xticks(x,['0','2.5','5','10'])
    b.grid(axis='y',lw=.75,color=grid)
    b.set_ylabel('All six gains positive (%)',labelpad=8)
    b.set_xlabel('Maximum study weight moved (%)',labelpad=7)
    b.bar(x,y,width=1.32,color=teal,zorder=3)
    for xi,yi in tail:
        b.annotate(f'{yi:.2f}%',(xi,yi),xytext=(0,5),ha='center',va='bottom',
                   textcoords='offset points',color=teal,size=9.5,weight='bold')
    legend=[Line2D([],[],linestyle='none',marker='o',ms=7,color=teal),
            Line2D([],[],color=sky,lw=2,marker='|',ms=9,mew=1.5)]
    fig.legend(legend,['Independent allocations','Range over all couplings'],ncol=2,
               loc='lower left',bbox_to_anchor=(.1,.002),fontsize=9,frameon=False,
               handletextpad=.45,columnspacing=1.2,handlelength=1.8,numpoints=1)
    output.parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(output,format='pdf',metadata={'CreationDate':None,'ModDate':None,
               'Title':'VoomPlus joint gains in the archived psoriasis applications'})
    plt.close(fig)


if __name__=='__main__':
    make(Path(sys.argv[1]),Path(sys.argv[2]))
