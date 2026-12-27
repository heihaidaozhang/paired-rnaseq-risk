"""Figures of the locked transfers and post hoc explanations."""
from figure_style import *
labels=['Psoriasis','Psoriasis','Both diagnoses','Psoriasis','Atopic dermatitis','Atopic dermatitis','Atopic dermatitis','Atopic, reused']
def transfer():
 t=read('transfer_summary')
 f=mk(5.15)
 top(f,.01,.958,'A','Replication fraction (%)')
 top(f,.586,.958,'B','Brier gain (×10⁻³)')
 # Locations in figure coordinates (three blocks grouped by analysis sequence).
 pts=[.778,.699,.558,.479,.400,.259,.180,.101]
 for title,y in [('Prespecified transfers',.853),('Added study and its two subgroups',.633),('Atopic dermatitis follow-up',.334)]:
    bg(f,.006,y-.025,.986,.050,faint)
    tx(f,.016,y,title,7.5,ink,True)
 for x,txt in [(.014,'Study'),(.155,'Clinical group')]:tx(f,x,.899,txt,7.0,slate,True)
 symbol(f,.324,.899,'D',ink,4.3,False);tx(f,.337,.899,'Forecast',7.1,slate)
 symbol(f,.453,.899,'o',cyan);tx(f,.466,.899,'Observed',7.1,slate)
 symbol(f,.616,.899,'o',cyan);tx(f,.63,.899,'Own mean',7.1,slate)
 symbol(f,.768,.899,'s',rust,4.3,False);tx(f,.782,.899,'Historical rate',7.1,slate)
 A=lambda x:.314+.246*x
 B=lambda x:.615+.32*(1000*x+40)/70
 for lo,hi in [(.66,.815),(.362,.597),(.064,.297)]:
    for x in [0,.25,.50,.75,1]:
        f.add_artist(mpl.lines.Line2D([A(x)]*2,[lo,hi],transform=f.transFigure,color=soft,lw=.6,zorder=-4))
    for x in [-.04,-.02,0,.02]:
        f.add_artist(mpl.lines.Line2D([B(x)]*2,[lo,hi],transform=f.transFigure,color=slate if x==0 else soft,lw=1 if x==0 else .6,zorder=-4))
 for j,(r,y) in enumerate(zip(t.itertuples(),pts)):
    tx(f,.014,y,'GSE'+str(r.study),7.15,ink)
    tx(f,.155,y,labels[j],7.0,ink)
    dash(f,A(min(r.meanP,r.meanY)),A(max(r.meanP,r.meanY)),y,grey,.85)
    bar(f,A(r.yMin),y-.0047,A(r.yMax)-A(r.yMin),.0094,ice)
    symbol(f,A(r.meanP),y,'D',ink,4.5,False)
    symbol(f,A(r.meanY),y,'o',cyan,5.1)
    for yy,v,lo,hi,m,col,fill in [(y+.014,r.gainBrier,r.gainMin,r.gainMax,'o',cyan,True),(y-.014,r.histGain,r.histMin,r.histMax,'s',rust,False)]:
        dash(f,B(lo),B(hi),yy,col,1.)
        symbol(f,B(v),yy,m,col,4.6,fill)
 for x in [0,25,50,75,100]:tx(f,A(x/100),.043,str(x),7.4,slate,a='center')
 for x in [-40,-20,0,20]:tx(f,B(x/1000),.043,str(x).replace('-','−'),7.4,slate,a='center')
 tx(f,.014,.043,'Points show the first assignment',7.0,slate)
 export(f,'Fig3_transfer')
def gradient():
 s=read('mix_summary').query('psoriasis>=0')
 x=s.psoriasis.to_numpy()
 f=mk(4.72)
 top(f,.01,.960,'A','Replacing atopic dermatitis pairs with psoriasis pairs within recorded batches')
 y=s.meanP.iloc[0]*100
 a=f.add_axes([.088,.559,.876,.337])
 a.set_xlim(-.25,12.26);a.set_ylim(28,96)
 frame(a,x,[30,50,70,90],'y')
 a.set_ylabel('Replication (%)',labelpad=4)
 a.set_xlabel('Psoriasis pairs in a panel of 12',labelpad=3)
 a.fill_between(x,100*(s.minimum.to_numpy()+s.meanP.to_numpy()),100*(s.maximum.to_numpy()+s.meanP.to_numpy()),facecolor=mint,lw=0)
 a.axhline(y,color=ink,ls=(0,(4,2)),lw=1.)
 a.plot(x,s['first']*100+y,'-o',color=gold,ms=2.4,lw=.8,zorder=4)
 a.plot(x,s.meanY*100,'o-',color=cyan,ms=4.3,lw=1.,zorder=6)
 tx(a,.08,89,'Mean of 24 paths',7.5,cyan,True)
 tx(a,.08,79,'First path',7.3,'#925904',True)
 tx(a,12,50.5,f'Fixed forecast  {y:.1f}%',7.2,ink,True,'right')
 top(f,.01,.414,'B','What happened to genes on the mapped source list?')
 t=read('skin_event_summary')
 rows=t.iloc[[0,1,5,6,7]].reset_index(drop=True)
 for x0,c,n in [(.016,cyan,'Same sign, significant'),(.277,ice,'Same sign, not significant'),(.585,salmon,'Opposite sign'),(.790,grey,'Filtered or zero')]:
    bar(f,x0,.346,.017,.024,c);tx(f,x0+.024,.358,n,7.1,slate)
 for j,r in enumerate(rows.itertuples()):
    y0=.294-j*.054
    tx(f,.013,y0,'GSE'+str(r.study),7.3)
    tx(f,.145,y0,'Psoriasis' if j<2 else 'Atopic dermatitis' if j<4 else 'Atopic, reused',7.1,slate)
    x0=.306
    for q,c in [(r.sameSigRate,cyan),(r.sameNonsigRate,ice),(r.oppositeRate,salmon),(r.zeroRate+r.filteredRate,grey)]:
        bar(f,x0,y0-.016,q*.60,.032,c);x0+=q*.60
    tx(f,.987,y0,'%.1f%%'%(r.sameSigRate*100),7.5,cyan,True,'right')
 for k in range(5):tx(f,.306+.15*k,.017,str(25*k)+'%',7,slate,a='center')
 export(f,'Fig4_composition')
def curve():
 t=read('rate_curves')
 f=mk(4.98)
 top(f,.010,.955,'A','How the reference changes the comparison')
 tx(f,.013,.898,'Target support',7.25,slate,True)
 tx(f,.310,.898,'Origin',7.25,slate,True)
 for c,name in zip([.535,.680,.810,.936],['Mean proxy','Split','Averaged','Raw']):
    tx(f,c,.898,name,7.2,slate,True,'center')
 r=read('external_reference')
 idx=[.822,.744,.666,.588]
 for y,p in zip(idx,r.itertuples()):
    tx(f,.012,y,'GSE'+str(p.study),7.6,ink,True)
    tx(f,.167,y,'%d panels'%p.panels,7.15,slate)
    tx(f,.31,y-.013,'External',7.15,ink)
    tx(f,.31,y+.023,'Internal',7.15,slate)
    tx(f,.535,y+.023,'%.5f'%p.internal,7.25,slate,False,'center')
    tx(f,.535,y-.013,'%.5f'%p.external,7.25,ink,False,'center')
    for c,g in zip([.680,.810,.936],[p.splitIn,p.averagedIn,p.rawIn]):
        tx(f,c,y+.023,fo(g*1000,3),7.2,slate,False,'center')
    for c,g in zip([.680,.810,.936],[p.splitGap,p.averagedGap,p.rawGap]):
        tx(f,c,y-.013,fo(g*1000,3),7.45,cyan if g>0 else rust,True,'center')
    rule(f,.01,y-.038,.977)
 tx(f,.013,.510,'Gaps are comparator loss minus direct loss (×10⁻³). Positive values favor direct correction.',7.3,slate)
 top(f,.01,.433,'B','Split and role-averaged rules')
 top(f,.537,.433,'C','Raw rule')
 for i in range(2):
    ax=f.add_axes([[.088,.6][i],.108,.375,.266])
    x=np.linspace(0,1,1000)
    g=t[t.study==306437]
    ax.set_xlim(0,100)
    ax.set_ylim(*([(-.78,2.0),(-42,9)][i]))
    frame(ax,[0,25,50,75,100],[[-.5,0,.5,1,1.5,2],[-40,-30,-20,-10,0]][i],'y')
    ax.axhline(0,color=slate,lw=.8)
    for row in g.itertuples():
        if (row.method=='raw')!=bool(i):continue
        y=(row.a+row.b*x+row.c*x*x)*1000
        c=dict(split=cyan,averaged=violet,raw=rust)[row.method]
        ax.plot(100*x,y,color=c,lw=1.)
        if np.isfinite(row.root1):
            for z in [row.root1,row.root2]:
                ax.scatter(100*z,0,s=14,edgecolors=c,c='white',linewidths=1,zorder=10)
        if row.method=='split':tx(ax,52,1.30,'Split',7.2,c,True,'center')
        if row.method=='averaged':tx(ax,53,-.385,'Averaged',7.2,c,True,'center')
    ax.set_xlabel('Hypothetical target fraction (%)')
    ax.set_ylabel('Loss gap (×10⁻³)')
 export(f,'FigS1_reference')
def calibration():
 f=mk(4.36)
 v=read('transfer_bins')
 t=read('transfer_summary').iloc[[0,1,2,5,6,7]]
 for j,row in enumerate(t.itertuples()):
    xx=.083+.317*(j%3); yy=.16+.42*(1-j//3)
    a=f.add_axes([xx,yy,.26,.31])
    b=v[(v.study==row.study)&(v.view==row.view)]
    assert b.encounters.sum()==row.mapped*14
    a.set_xlim(0,1);a.set_ylim(0,1)
    frame(a,[0,.5,1],[0,.5,1])
    a.plot([0,1],[0,1],color=slate,ls='--',lw=.8)
    a.plot(b.predicted,b.observed,color=teal,lw=.85)
    a.scatter(b.predicted,b.observed,s=2+b.encounters/(14*row.mapped)*145,color=teal,edgecolor='white',linewidth=.5,clip_on=False,zorder=5)
    if j%3:a.tick_params(labelleft=False)
    if j<3:a.tick_params(labelbottom=False)
    tx(f,xx,yy+.36,'GSE'+str(row.study),8,ink,True)
    tx(f,xx+.257,yy+.36,('Psoriasis' if j<2 else 'Mixed' if j==2 else 'Atopic' if j<5 else 'Reused'),7.3,slate,a='right')
 tx(f,.012,.539,'Observed frequency',8,ink,rotation=90,a='center')
 tx(f,.532,.044,'Mean predicted probability in bin',8,ink,a='center')
 export(f,'FigS2_calibration')
if __name__=='__main__':transfer();gradient();curve();calibration()
