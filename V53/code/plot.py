from analysis import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
navy='#172E46';teal='#00746F';rust='#B44927';grey='#597186'
plt.rcParams.update({'pdf.fonttype':42,'font.size':9,'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,'axes.edgecolor':'#ACBAC6','axes.labelcolor':navy,'ytick.color':navy,'xtick.color':grey,'text.color':navy,'axes.titlecolor':navy})
def frame(ax,label,title,ticks,labels):
    ax.set_title(label+'   '+title,loc='left',pad=13,weight='bold',fontsize=10)
    ax.axvline(0,color=grey,lw=.85);ax.grid(axis='x',lw=.55,color='#DFE6EB');ax.set_axisbelow(True)
    ax.set_yticks(ticks,labels);ax.tick_params(axis='y',length=0,pad=6)
    ax.tick_params(axis='x',length=3)
def main():
    b=pd.read_csv(R/'benchmark_first.csv')
    t=b.query("method=='Isotonic'").set_index('target').loc[['244679','283313','306437P','306437A','137430','141571']]
    fig=plt.figure(figsize=(7.33,7.55))
    axs=[fig.add_axes(u) for u in [[.215,.605,.365,.30],[.65,.605,.32,.30],[.215,.125,.365,.31],[.733,.125,.237,.31]]]
    ax,bx,cx,dx=axs
    ys=np.arange(6)[::-1];labs=['244679  PsO','283313  PsO','306437  PsO','306437  AD','137430  AD','141571  AD']
    for a,letter,v,title,lab in [(ax,'A',t.deltaBrier*1000,'Brier difference','Change from frozen (× 1,000)'),(bx,'B',t.deltaMAE*100,'Absolute rate error','Change (percentage points)')]:
        frame(a,letter,title,ys,labs if a==ax else ['']*6)
        a.set_ylim(-.6,5.6);a.set_xlabel(lab,labelpad=7)
        for j,val in enumerate(v):
            color=teal if val<0 else rust
            a.plot([0,val],[5-j]*2,color=color,lw=2.5)
            a.scatter(val,5-j,s=31,color=color,marker='o' if j<3 else 's',zorder=3)
        a.set_xlim((-12,22) if a==ax else (-2,2))
    m=pd.read_csv(R/'modules.csv')
    order=['IL17_response','Type2_response','Interferon','Epidermal_stress','Cell_cycle','Differentiation']
    frame(cx,'C','Paired expression contrasts',ys,['IL-17 response','Type 2 response','Interferon','Epidermal stress','Cell cycle','Differentiation'])
    for study,col,off,mark in [(306437,navy,.14,'o'),(121212,rust,-.14,'^')]:
        a=m[m.study==study].set_index('variable').loc[order]
        cx.errorbar(a.contrast,ys+off,xerr=[a.contrast-a.low,a.high-a.contrast],fmt=mark,ms=4,lw=1.25,capsize=2,color=col,label=str(study))
    cx.set_xlabel('PsO minus AD (log₂ scale)',labelpad=7)
    cx.legend(loc='upper center',bbox_to_anchor=(.48,-.235),frameon=False,ncol=2,columnspacing=1,handletextpad=.15)
    v=pd.read_csv(R/'reversal.csv').query("method=='Isotonic' and view=='matched'").iloc[0]
    frame(dx,'D','Score contrast',[2,1,0],['Total','Rate','Residual'])
    dx.barh([2,1,0],1000*np.array([v.difference,v.levelTerm,v.shapeTerm]),color=[navy,teal,grey],height=.42)
    for j,val in enumerate([v.difference,v.levelTerm,v.shapeTerm]):
        dx.text(-.15 if j<2 else -2.1,2-j,f'{val*1000:.2f}',ha='right',va='center',color='white' if j<2 else navy,fontsize=8)
    dx.set_xlabel('PsO minus AD\n(× 1,000)',labelpad=7);dx.set_xlim(-16.5,.5)
    fig.savefig(R/'Fig6_reversal.pdf',metadata={'CreationDate':None})
if __name__=='__main__':main()