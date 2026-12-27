"""Design diagram and visual abstract. No patient identifiers."""
from figure_style import *
def arrow(f,x0,x1,y,c=grey):
 f.add_artist(FancyArrowPatch((x0,y),(x1,y),arrowstyle='-|>',mutation_scale=9,color=c,lw=1,transform=f.transFigure))
def design():
 f=mk(4.97)
 top(f,.01,.964,'A','Can the procedure estimate risk in a new study?')
 tx(f,.013,.904,'5 large studies',8.3,cyan,True)
 tx(f,.202,.904,'1,102 eligible pairs',8.3,ink,True)
 tx(f,.525,.904,'108 pairs per study in each assignment',8.0,slate)
 rule(f,.012,.872,.973)
 xs=np.r_[.100,np.linspace(.278,.695,6),.846,.932]
 for i,xx in enumerate(xs):
    color=(violet if i==0 else (cyan if i<7 else rust))
    for j in range(12):
        symbol(f,xx+((j%4)-1.5)*.015,.741+(j//4-1)*.022,'o',color,3.9)
    if i:tx(f,xx,.674,'B%d'%i,7.3,color,True,'center')
    else:tx(f,xx,.674,'12 pairs',7.3,color,True,'center')
 for x,s,c in [(.10,'Discovery',violet),(.485,'72 pairs to estimate risk',cyan),(.889,'24 for reference',rust)]:
    tx(f,x,.819,s,8,c,True,'center')
 tx(f,.012,.596,'Direct',7.9,ink,True)
 tx(f,.012,.514,'Split',7.9,ink,True)
 for y,x0,x1,c,s in [(.596,.233,.738,pale,'Use all six blocks for correction'),
                    (.514,.233,.568,fblue,'Learn on four blocks'),
                    (.514,.574,.738,mint,'Use two blocks')]:
    bar(f,x0,y-.03,x1-x0,.06,c)
    tx(f,(x0+x1)/2,y,s,7.55,ink,True,'center')
 bar(f,.798,.484,.182,.142,'#FBEDE7')
 tx(f,.889,.577,'Same two',7.7,rust,True,'center')
 tx(f,.889,.531,'held-out blocks',7.1,rust,True,'center')
 for y in [.596,.514]:arrow(f,.74,.796,y)
 rule(f,.012,.439,.973)
 top(f,.01,.380,'B','Do the original gene probabilities transfer without target recalibration?')
 tx(f,.015,.304,'Historical skin study',8.0,violet,True)
 tx(f,.015,.250,'GSE154200',7.5,slate)
 tx(f,.015,.191,'5,141 discoveries',8.15,ink,True)
 tx(f,.015,.143,'14 pilot forecasts',8.15,ink,True)
 tx(f,.015,.064,'List, signs and probabilities fixed',7.0,slate)
 for y,label,study,pairs,c in [
    (.301,'Primary','2 psoriasis studies','42 pairs',cyan),
    (.225,'Added','1 mixed study','33 pairs',blue),
    (.149,'Follow-up','2 atopic dermatitis trials','71 pairs',violet),
    (.073,'Sensitivity','1 reused cohort','19 pairs',slate)]:
    arrow(f,.342,.403,y,c)
    tx(f,.425,y,label,7.6,c,True)
    tx(f,.563,y,study,7.6,ink)
    tx(f,.98,y,pairs,7.6,ink,True,'right')
 for y in [.339,.263,.187,.111,.035]:rule(f,.420,y,.56)
 export(f,'Fig1_design')
def graphic():
 f=mk(4.8,11.25)
 t=read('transfer_summary')
 q=read('primary')
 assert list(q.study)==[177040,137143,193677,141221,116006] and list(q.success)==[True,True,False,True,False]
 t=t.iloc[[0,1,2,5,6]]
 assert list(t.study)==[244679,283313,306437,137430,141571]
 tx(f,.013,.925,'Will these genes replicate in 12 new pairs?',16,ink,True)
 tx(f,.983,.925,'10 external studies   /   1,248 pairs',12.4,slate,True,'right')
 rule(f,.012,.857,.972,cyan,1.)
 tx(f,.014,.775,'Risk estimation in 5 large studies',14,ink,True)
 tx(f,.014,.685,'72 pairs per comparison, 24 for reference',12,slate)
 tx(f,.014,.614,'and 12 for discovery in each study',12,slate)
 for j,r in enumerate(q.itertuples()):
    y=.514-j*.084
    tx(f,.015,y,['Monocytes','T cells','Gut','Adipose','Lupus blood'][j],12,ink)
    tx(f,.393,y,'Direct correction closer' if r.success else 'No discoveries',12,cyan if r.success else rust,True,'right')
 rule(f,.014,.12,.379)
 tx(f,.014,.061,'The five-study criterion failed.',12.7,ink,True)
 f.add_artist(mpl.lines.Line2D([.417]*2,[.022,.813],transform=f.transFigure,color=soft,lw=1))
 tx(f,.441,.775,'Replication in 5 external skin studies',14,ink,True)
 tx(f,.442,.687,'Replication (%)',12,slate)
 symbol(f,.651,.687,'D',ink,7.3,False);tx(f,.667,.687,'Forecast',12)
 symbol(f,.808,.687,'o',cyan,8);symbol(f,.826,.687,'o',rust,8)
 tx(f,.842,.687,'Observed',12)
 ax=f.add_axes([.658,.149,.248,.45])
 frame(ax,[0,25,50,75,100],[],'x')
 ax.tick_params(labelsize=12)
 ax.set_xlim(-1,101);ax.set_ylim(-.6,4.6)
 for j,(rr,name) in enumerate(zip(t.itertuples(),['Psoriasis','Psoriasis','Mixed diagnoses','Atopic dermatitis','Atopic dermatitis'])):
    y=4-j
    yy=.149+.45*(y+.6)/5.2
    tx(f,.442,yy,name,12,ink)
    v=100*rr.meanY;m=100*rr.meanP
    color=cyan if v>m else rust
    ax.plot([m,v],[y,y],color=grey,lw=1.)
    ax.plot([m],[y],'D',ms=6.8,mec=ink,mfc='white')
    ax.plot([v],[y],'o',color=color,ms=8)
    tx(f,.983,yy,f'{v:.1f}%',12,color,True,'right')
 tx(f,.441,.048,'The forecasts missed in both directions.',12.4,ink,True)
 export(f,'Graphical_abstract')
if __name__=='__main__':design();graphic()
