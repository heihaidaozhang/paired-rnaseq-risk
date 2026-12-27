"""Figure 2. All observed assignments retained. There are no imputed zero-risk bars."""
from figure_style import *
from matplotlib.ticker import NullLocator
def risk():
 p=read('primary')
 r=read('redraw_summary').set_index('study')
 f=mk(6.17)
 names=['Monocytes','T cells','Gut','Adipose','Lupus blood']
 top(f,.010,.967,'A','How much of the loss gap came from assigning roles?')
 bar(f,.222,.899,.020,.019,teal);tx(f,.251,.908,'Role assignment',7.8)
 bar(f,.48,.899,.020,.019,violet);tx(f,.51,.908,'Gap after averaging',7.8)
 tx(f,.985,.908,'Role share',7.6,slate,True,'right')
 ax=f.add_axes([.22,.586,.54,.296])
 frame(ax,np.arange(0,11,2),[],'x')
 ax.set_xlim(0,10.15);ax.set_ylim(-.5,4.5)
 ax.set_xlabel('Squared loss of split minus direct rule  (× 1,000)',labelpad=5)
 for i,(_,row) in enumerate(p.iterrows()):
    y=4-i
    tx(ax,-3.87,y,names[i],8.05,ink,True,clip_on=False)
    tx(ax,-.22,y,str(row.study),7.35,slate,a='right',clip_on=False)
    if row.rows>0:
        v=row['mean']*1000;part=row.allocation*1000
        assert abs(v-part-row.gainAvg*1000)<1e-10 and v>=part>=0
        ax.barh(y,part,color=teal,height=.47)
        ax.barh(y,v-part,color=violet,left=part,height=.47)
        tx(ax,v+.20,y,f'{v:.3f}',7.8,ink,True,clip_on=False)
        tx(f,.985,.586+(y+.5)/5*.296,f'{100*part/v:.1f}%',8.1,teal,True,'right')
    else:
        tx(ax,.10,y,'Empty discovery list',7.7,slate,bbox=dict(facecolor='white',edgecolor='none',pad=.35))
        tx(f,.985,.586+(y+.5)/5*.296,'—',8.1,slate,False,'right')
 rule(f,.01,.487,.979)
 top(f,.010,.440,'B','What changed when discovery participants were drawn again?')
 symbol(f,.231,.380,'s',teal,5)
 tx(f,.245,.380,'Direct rule favored',7.7)
 symbol(f,.495,.380,'x',rust,4.9)
 tx(f,.508,.380,'Empty discovery list',7.7)
 tx(f,.987,.380,'Favorable / all',7.65,slate,True,'right')
 x=np.linspace(.229,.794,24)
 for i,(_,row) in enumerate(p.iterrows()):
    y=.319-i*.058
    g=int(row.study);v=read('redraw'+str(g))
    assert len(v)==24 and list(v.draw)==list(range(1,25))
    assert ((v.delta>1e-14)|(v.rows.eq(0)&v.delta.isna())).all()
    k=int((v.delta>1e-14).sum());assert k==r.loc[g,'wins']
    tx(f,.014,y,names[i],8.05,ink,True)
    tx(f,.208,y,str(g),7.35,slate,a='right')
    for xx,positive in zip(x,v.rows>0):symbol(f,xx,y,'s' if positive else 'x',teal if positive else rust,5.8 if positive else 5.35)
    tx(f,.985,y,f'{k} / 24',8,ink,True,'right')
 for j,xx in enumerate(x):
    if j in [0,3,7,11,15,19,23]:tx(f,xx,.041,str(j+1),7.15,slate,a='center')
 rule(f,.222,.060,.580)
 tx(f,.209,.041,'Redraw',7.5,slate,a='right')
 export(f,'Fig2_risk')
if __name__=='__main__':risk()
