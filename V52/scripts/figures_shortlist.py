"""Supplementary Fig S3. Show the pre-existing ranks and counts under native testing."""
from figure_style import *
def chart():
 df=read('shortlist_summary')
 s=df[~df.view.isin(['atopic','psoriasis'])]
 d=s[s.rule=='discovery'].set_index('study')
 q=s[s.rule=='QL'].set_index('study')
 v=s[s.rule=='voom'].set_index('study')
 assert len(q)==6 and np.all(q.rankLoss<d.rankLoss) and np.all(q.rankLoss<v.rankLoss)
 f=mk(5.55)
 top(f,.012,.964,'A','How well did each source ranking predict replication?')
 for j,(m,t,c) in enumerate([('o','QL pilot',cyan),('s','voom pilot',violet),('^','Discovery alone',gold)]):
    x=.269+j*.213
    symbol(f,x,.899,m,c,4.8,True)
    tx(f,x+.014,.899,t,7.8,ink)
 def axis(y,height):
    ax=f.add_axes([.269,y,.584,height])
    ax.set_ylim(-.6,5.6)
    for i,(st,t) in enumerate(zip(q.index,['Psoriasis','Psoriasis','Mixed','Atopic dermatitis','Atopic dermatitis','Atopic, reused'])):
        z=y+(5-i+.6)/6.2*height
        tx(f,.014,z,t,7.25,ink,True)
        tx(f,.249,z,'GSE'+str(st),7.25,slate,a='right')
    return ax
 a=axis(.597,.269)
 a.set_xlim(.559,.861);frame(a,[.6,.65,.7,.75,.8,.85],[],'x')
 a.set_xlabel('Area under the receiver operating characteristic curve')
 for i,e in enumerate(q.index):
    p=5-i
    low=1-max(d.at[e,'rankLoss'],v.at[e,'rankLoss'])
    hi=1-q.at[e,'rankLoss']
    across(a,p,low,hi,grey,1.)
    for m,t,c in [('^',d,gold),('s',v,violet),('o',q,cyan)]:
        a.plot(1-t.at[e,'rankLoss'],p,marker=m,color=c,ms=5.4,mew=.55,mec='white')
    tx(f,.985,.597+(p+.6)/6.2*.269,f'{hi:.3f}',7.7,cyan,True,'right')
 tx(f,.985,.899,'QL pilot',7.6,cyan,True,'right')
 rule(f,.013,.493,.972)
 top(f,.012,.449,'B','How many of the 100 highest-ranked genes replicated?')
 symbol(f,.270,.386,'D',ink,4.4,False);tx(f,.286,.386,'QL prediction',7.55)
 symbol(f,.46,.386,'o',cyan,5.0);tx(f,.476,.386,'First assignment',7.55)
 bar(f,.665,.381,.037,.010,ice);tx(f,.714,.386,'Range',7.55)
 tx(f,.985,.386,'Observed',7.6,cyan,True,'right')
 a=axis(.091,.266)
 a.set_xlim(-1,101);frame(a,[0,20,40,60,80,100],[],'x')
 a.set_xlabel('Mean calls per 100 genes')
 for i,e in enumerate(q.index):
    p=5-i;row=q.loc[e]
    across(a,p,row.expectedCalls,row.observedCalls,grey,.8)
    a.barh(p,row.observedCallsMax-row.observedCallsMin,left=row.observedCallsMin,height=.25,color=ice,linewidth=0,zorder=2.02)
    a.plot(row.expectedCalls,p,marker='D',mec=ink,mfc='white',ms=4.5,mew=1.,zorder=3)
    a.plot(row.observedCalls,p,marker='o',color=cyan,ms=5.5,mec='white',mew=.6,zorder=3.1)
    tx(f,.985,.091+(p+.6)/6.2*.266,f'{row.observedCalls:.2f}',7.7,cyan,True,'right')
 export(f,'FigS3_shortlist')
if __name__=='__main__':chart()
