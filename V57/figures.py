"""Print-ready figures. Use stored aggregate tables or a completed reproduction."""
from diagnostics import *
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9.2,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False})
blue='#143856';teal='#00796E';gold='#BD4C15';grey='#52687A';lite='#EAF1F5'
out=P('figures');out.mkdir(exist_ok=True)
t=read('summary');x=select(t);z=select(t,'repeat')
nms=['Psoriasis','Psoriasis','AD','AD','AD','HS','HS','Vitiligo','HS transfer','HS transfer','Kaposi sarcoma','Naevus']
rows=np.arange(12)+np.repeat([0,.65,1.3],[8,2,2])
def save(f,name):
    f.savefig(out/(name+'.pdf'),bbox_inches='tight',pad_inches=.14,metadata={'CreationDate':None})
    plt.close(f)
def layout(a,lab):
    a.set_ylim(rows[-1]+.7,-.7)
    for i,y in enumerate(rows):
        if i%2==0:a.axhspan(y-.5,y+.5,color='#F1F5F8',lw=0,zorder=-2)
        if lab:a.text(-.028,y,nms[i]+'   '+str(ids[i]),ha='right',va='center',transform=a.get_yaxis_transform(),fontsize=8.4,color=blue)
    for y in [8,10.65]:a.axhline(y=y,lw=.85,color='#A7B7C5')
    a.set_yticks([]);a.tick_params(length=0,colors=grey)
    a.axvline(0,color=grey,lw=.8,ls='--')
fig,axs=plt.subplots(1,2,figsize=(8.7,5.65))
fig.subplots_adjust(left=.275,right=.98,wspace=.13,bottom=.13,top=.84)
for j,(a,k,label) in enumerate(zip(axs,['db','da'],['Brier score','Absolute rate error (pp)'])):
    layout(a,j==0)
    for i,y in enumerate(rows):
        for offset,frame in [(-.16,x),(.16,z)]:
            w=frame.iloc[i];v=np.array([w[k+'6'],w[k+'12']])*(1 if j==0 else 100)
            a.plot(v,[y+offset]*2,lw=1.2,color='#8EA3B3')
            for u,mark,c in zip(v,['o','D'],[gold,teal]):
                a.plot(u,y+offset,marker=mark,ms=4.6,mec=c,mfc=c if offset<0 else 'white',mew=.95)
    a.set_title(('a   ' if not j else 'b   ')+label,loc='left',color=blue,weight='bold',pad=9)
    lim=max(np.max(abs(np.array(frame[[k+'6',k+'12']]))) for frame in [x,z])
    lim=max(.32,lim*1.06)*(1 if not j else 100)
    a.set_xlim(-lim,lim)
    a.set_xlabel('Main better     ←     0     →     Gene better',fontsize=8.6,color=grey)
fig.text(.024,.921,'Main minus Gene',color=blue,fontsize=12,weight='bold')
fig.legend([Line2D([],[],marker=m,ls='',mec=c,mfc=fill,ms=5) for fill0 in [True,False] for m,c in [('o',gold),('D',teal)] for fill in [c if fill0 else 'white']],['First, 6','First, 12','Mean, 6','Mean, 12'],ncol=4,frameon=False,loc='upper right',bbox_to_anchor=(.99,.97),columnspacing=1.1,handletextpad=.35)
save(fig,'Fig1')
fig,axs=plt.subplots(1,2,figsize=(8.7,5.2),gridspec_kw={'width_ratios':[1,1.34]})
fig.subplots_adjust(left=.27,right=.965,wspace=.18,bottom=.13,top=.83)
a=axs[0];layout(a,True)
for i,y in enumerate(rows):
    w=x.iloc[i]
    a.barh(y-.13,w.rate_term,height=.25,color=blue)
    a.barh(y+.13,w.alignment,height=.25,color=gold)
    a.plot(w.change,y,'o',mec='white',ms=6,color=teal)
a.set_title('a   Change in Brier contrast',loc='left',fontsize=10,weight='bold',color=blue)
a.set_xlabel('Full panel minus half average',color=grey,fontsize=8.5)
fig.legend([Line2D([],[],marker=m,color=c,ls='') for m,c in [('s',blue),('s',gold),('o',teal)]],['Rate','Alignment','Total'],loc='upper left',bbox_to_anchor=(.24,.98),frameon=False,ncol=3,columnspacing=.8,handletextpad=.2)
a=axs[1];a.set_ylim(rows[-1]+.7,-.7);a.set_xlim(-.5,5.5);a.set_yticks([])
for j,(key,name) in enumerate(zip(['QL','voom','strict','relaxed','effect','common'],['QL','Voom','1%','10%','Effect','Shared'])):
    a.text(j,rows[-1]+1.17,name,ha='center',color=grey,fontsize=8.4)
    v=t[(t.method=='Main')&(t.endpoint==key)&(t.scope=='repeat')].set_index('study').loc[ids]
    for i,y in enumerate(rows):
        hi,lo=int(v.iloc[i].reverse),int(v.iloc[i].opposite)
        a.add_patch(plt.Rectangle((j-.48,y-.47),.96,.94,color=lite,ec='none'))
        for hn,dx,c in [(hi,-.19,teal),(lo,.19,gold)]:a.text(j+dx,y,str(hn),ha='center',va='center',color=c if hn else '#92A1AC',fontsize=8.6,weight='bold' if hn else 'normal')
a.set_xticks([]);a.set_title('b   Joint reversals in 12 assignments',loc='left',fontsize=10,weight='bold',color=blue)
for j,(txt,c) in enumerate([('Gene → Main',teal),('Main → Gene',gold)]):fig.text(.625+j*.167,.927,txt,color=c,weight='bold')
save(fig,'Fig2')
fig=plt.figure(figsize=(9.4,4.8));fig.patch.set_facecolor('#F2F6F9')
def label(x,y,text,sz=11,color=blue,b=False):
    fig.text(x,y,text,fontsize=sz,color=color,weight='bold' if b else 'normal',va='center')
label(.04,.91,'Can a larger validation panel change the winner?',19,blue,True)
label(.04,.825,'Same gene probabilities   ·   Two halves of six paired participants   ·   One pooled test of twelve',11,grey)
for j,(e,name) in enumerate([(268958,'ESPRIT'),(197056,'ARROW')]):
    w=x.loc[e]
    a=.04+.47*j
    fig.add_artist(FancyBboxPatch((a,.25),.443,.48,transform=fig.transFigure,boxstyle='round,pad=.008,rounding_size=.014',color='white',ec='none'))
    label(a+.02,.67,name+'   /   GSE'+str(e),12,blue,True)
    label(a+.02,.578,'Paired participants',10,grey)
    label(a+.02,.50,'Concordant calls',10,grey)
    label(a+.02,.419,'Brier difference',10,grey)
    label(a+.02,.338,'Rate error gap (pp)',10,grey)
    for k,size in enumerate(['6','12']):
        color=gold if w['db'+size]>0 else teal
        left=a+.218+k*.112
        for yy,val in zip([.578,.50,.419,.338],[size,f"{100*w['yield'+size]:.1f}%",f"{w['db'+size]:+.3f}",f"{100*w['da'+size]:+.2f}"]):
            label(left,yy,val,11,color if yy<.49 else blue,True)
label(.04,.157,'Main minus Gene',10,blue,True);label(.238,.157,'Positive favours Gene',10,gold,True);label(.51,.157,'Negative favours Main',10,teal,True)
label(.04,.067,'Only one psoriasis study reversed on both errors. Each comparison uses the first locked assignment.',10.7)
save(fig,'Graphical_abstract')
