"""Assignment sensitivity for the two original target series. No simulation."""
from figure_style import *
from matplotlib.ticker import MaxNLocator

def percent(v):return f'{100*v:.1f}%'
def chart():
    s=read('pool_decisions').set_index('study')
    g=read('pool_graph').iloc[0]
    z=read('pool_centiles')
    assert s.loc[244679,'assignments']==512 and s.loc[283313,'assignments']==18564
    assert int(g.edges)==668304 and g.neighbors==72
    assert int(g.crossing)==round(g.edges*g.crossFraction)
    fig=mk(5.56)
    xoffs=(.090,.563)
    colors=(cyan,rust)
    u=z.query('quantity in ("gainBrier","gainHistory")').value*1000
    low,high=min(u.min(),0.),max(u.max(),0.)
    pad=(high-low)*.043
    ticks=MaxNLocator(nbins=6,steps=[1,2,2.5,5,10]).tick_values(low,high)
    ticks=ticks[(ticks>=low-pad)&(ticks<=high+pad)]
    dash(fig,.087,.126,.881,cyan,1.)
    tx(fig,.139,.881,'Pilot mean',7.7)
    dash(fig,.314,.353,.881,rust,1.,'--')
    tx(fig,.367,.881,'Historical rate',7.7)
    symbol(fig,.596,.881,'o',cyan,5,False)
    tx(fig,.612,.881,'First assignment vs pilot mean',7.7)
    for j,e in enumerate((244679,283313)):
        x=xoffs[j]
        t=s.loc[e]
        top(fig,.008+.497*j,.962,'AB'[j],f'GSE{e}   /   '+('sampled' if j==0 else 'complete'))
        a=fig.add_axes([x,.541,.399,.272])
        a.set(xlim=(0,100),ylim=(low-pad,high+pad))
        frame(a,[0,25,50,75,100],ticks,'y')
        a.set_xlabel('Assignment percentile')
        if j==0:a.set_ylabel('Brier gain (×10⁻³)')
        a.axhline(0,lw=.85,color=ink)
        for i,k in enumerate(('gainBrier','gainHistory')):
            d=z[(z.study==e)&(z.quantity==k)].sort_values('percentile')
            assert np.array_equal(d.percentile,np.arange(101)) and np.all(np.diff(d.value)>=0)
            a.plot(d.percentile,1000*d.value,color=colors[i],lw=1.,ls='-' if i==0 else (0,(3.8,2.4)))
        a.plot(100*t.fractionAtOrBelow,1000*t.firstGain,'o',ms=5.1,mec=cyan,mfc='white',mew=1.,clip_on=False)
        tx(fig,x,.398,'Positive gain over pilot mean',7.5,slate)
        tx(fig,x+.398,.398,percent(t.winProbability),8.4,cyan,True,'right')
        tx(fig,x,.357,f'{int(t.favorable):,} / {int(t.assignments):,}',7.7,ink,True)
        right=('95% MC interval  '+percent(t.mcLo)+'–'+percent(t.mcHi)) if not j else 'All 12-pair panels'
        tx(fig,x+.398,.357,right,7.2,slate,False,'right')
        tx(fig,x,.316,'Positive gain over historical rate',7.5,slate)
        tx(fig,x+.398,.316,f'{int(t.historyWins):,}',8.1,rust,True,'right')
    rule(fig,.012,.271,.971)
    top(fig,.008,.226,'C','GSE283313   /   A one-participant exchange can change the decision')
    rows=[
      ('First panel','neighbors with a change',int(g.firstChanges),72),
      ('All panels','edges with a change',int(g.crossing),int(g.edges)),
      ('After a positive gain','neighbors without a gain',int(g.crossing),72*int(s.loc[283313,'favorable']))]
    for j,(name,kind,num,den) in enumerate(rows):
        x=.022+.331*j
        tx(fig,x,.163,name,7.5,slate,True)
        tx(fig,x,.106,percent(num/den),11.1,ink,True)
        tx(fig,x+.302,.105,f'{num:,} / {den:,}',7.5,ink,False,'right')
        bar(fig,x,.063,.301,.013,soft)
        bar(fig,x,.063,.301*num/den,.013,violet)
        tx(fig,x,.028,kind,7.2,slate)
    export(fig,'FigS4_assignments')
if __name__=='__main__':chart()
