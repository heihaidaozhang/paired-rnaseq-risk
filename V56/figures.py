"""Vector figures from public aggregate tables."""
from pathlib import Path as P
import numpy as np,pandas as pd,matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
C='#123650';B='#137e83';R='#c34c29';G='#667787';L='#dae3e9'
plt.rcParams.update({'font.size':9.2,'text.color':C,'axes.labelcolor':C,'xtick.color':C,'ytick.color':C,'axes.titleweight':'bold','axes.titlecolor':C,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':L})
d=P('results') if P('results/summary.csv').exists() else P('expected')
out=P('paper/figures');out.mkdir(exist_ok=True,parents=True)
read=lambda f:pd.read_csv(f,dtype={'study':str})
s=read(d/'summary.csv');ids='330551 193309 151243 155176 311770'.split()
labs=['AD  330551','AD  193309','HS  151243','HS  155176','VIT  311770']
def base(ax,title,ticks,names):
    ax.set_title(title,loc='left',pad=13,fontsize=10)
    ax.set_yticks(ticks,names);ax.tick_params(length=0,pad=6);ax.set_axisbelow(True);ax.grid(axis='x',color=L,lw=.55)
    ax.set_ylim(max(ticks)+.6,-.6)
def dot(ax,x,y,color,marker='o'):
    ax.scatter(x,y,c=color,edgecolor='white',linewidth=.5,s=44,marker=marker,zorder=4)
def key(fig,items):
    fig.legend([Line2D([],[],color=c,marker=m,lw=0,ms=6) for c,m,t in items],[t for c,m,t in items],loc='lower center',frameon=False,ncol=len(items),fontsize=9,handletextpad=.3,columnspacing=1.5)
def save(fig,name):
    fig.savefig(out/(name+'.pdf'),bbox_inches='tight',pad_inches=.12,metadata={'CreationDate':None});plt.close(fig)
t=s[(s.method=='Projected')&(s.draws==1)&(s.design=='historic')].set_index('study').loc[ids]
y=np.arange(5)
fig,ax=plt.subplots(1,3,figsize=(8.9,3.2),gridspec_kw={'width_ratios':[1,1,1.75]})
fig.subplots_adjust(bottom=.24,wspace=.25)
for j,(k,title) in enumerate([('auc','a   AUROC'),('ap','b   Average precision')]):
    base(ax[j],title,y,labs if j==0 else ['']*5)
    ax[j].set_xlim(0,1.03);ax[j].set_xticks([0,.5,1])
    for i,x in enumerate(t[k]):
        ax[j].plot([0,x],[i,i],color=L,lw=3)
        dot(ax[j],x,i,C)
        ax[j].text(x-.055 if x>.4 else x+.06,i,f'{x:.3f}',va='center',ha='right' if x>.4 else 'left',fontsize=8)
a=ax[2];base(a,'c   Replications on the mapped list',y,['']*5);a.set_xlim(-200,3500);a.set_xticks([0,1000,2000,3000])
for i,(x,z) in enumerate(zip(t.expected,t.observed)):
    a.plot([x,z],[i,i],lw=1.7,color=G)
    dot(a,x,i,R,'D');dot(a,z,i,B)
    for n,c in [(x,R),(z,B)]:a.text(n,i-.16 if c==R else i+.16,f'{n:,.0f}',color=c,ha='center',va='bottom' if c==R else 'top',fontsize=8)
key(fig,[(R,'D','Forecast count'),(B,'o','Observed count')]);save(fig,'Fig1')
tech=P('technical/tables')
m=read(tech/'markers.csv');r=read(tech/'common_refit.csv').set_index('study').loc[ids]
fig,ax=plt.subplots(1,2,figsize=(8.5,3.45));fig.subplots_adjust(bottom=.24,wspace=.3)
base(ax[0],'a   Concordant calls (%)',y,labs);base(ax[1],'b   Lesion minus control (log scale)',y,['']*5)
for i,(u,v) in enumerate(zip(100*t.rate,100*r.refit_rate)):
    ax[0].plot([u,v],[i,i],c=G);dot(ax[0],u,i,C,'s');dot(ax[0],v,i,B)
ax[0].set_xlim(-3,76)
for p,c,h,sym in [('pigment',R,-.13,'D'),('epidermal',C,.13,'^')]:
    w=m[m.program==p].set_index('study').loc[ids]
    ax[1].hlines(y+h,w.lo,w.hi,color=c,lw=1.4);dot(ax[1],w['mean'],y+h,c,sym)
ax[1].axvline(0,color=G,lw=.8)
key(fig,[(C,'s','Native tests'),(B,'o','Common refit'),(R,'D','Pigmentation'),(C,'^','Epidermal response')]);save(fig,'Fig2')
p=read(d/'reversals.csv');w=p[p.comparison=='Main']
fig,ax=plt.subplots(1,2,figsize=(8.9,3.25));fig.subplots_adjust(bottom=.24,wspace=.16)
for j,(x,ttl,scale) in enumerate([('db','a   Brier score difference',1),('da','b   Absolute rate error difference (pp)',100)]):
    a=ax[j];base(a,ttl,np.arange(3),['66511  transferred','67785  transferred','63980  local'] if j==0 else ['']*3)
    a.axvline(0,c=C,lw=.8);a.set_xlim((-.115,.115) if j==0 else (-26,26))
    for i,e in enumerate(['66511','67785','63980']):
        for size,col,offset,shape in [('6',R,-.12,'D'),('12',B,.12,'o')]:
            z=w[w.study==e][x+size]*scale
            a.scatter(z,np.full(len(z),i+offset),s=10,alpha=.28,color=col,edgecolor='none')
            dot(a,z.mean(),i+offset,col,shape)
    a.set_xlabel('Main minus Gene')
key(fig,[(R,'D','Six pairs, both halves'),(B,'o','Twelve pairs')]);save(fig,'Fig3')
fig,ax=plt.subplots(1,2,figsize=(8.9,3.45));fig.subplots_adjust(bottom=.24,wspace=.18)
q=pd.concat(read(d/('decisions'+ds+e+'.csv')).head(1) for ds,e in [('remote','66511'),('remote','67785'),('local12','63980'),('local6','66511'),('local6','67785')])
names=['66511   transferred 12','67785   transferred 12','63980   local 12','66511   local 6','67785   local 6']
base(ax[0],'a   First assignment (%)',y,names);base(ax[1],'b   Coverage over 24 assignments',y,['']*5)
for i,u in enumerate(q.itertuples()):
    x=s[(s.study==u.study)&(s.design==u.design)&(s.method=='Gene')]
    g=x[x.draws==1].iloc[0];c=x[x.draws==24].iloc[0].covered
    ax[0].plot([100*u.lo/u.n,100*u.hi/u.n],[i,i],color=L,lw=7,solid_capstyle='round')
    dot(ax[0],100*g.expected/u.n,i,C,'s');dot(ax[0],100*u.rate,i,R,'D')
    ax[1].barh(i,24,color=L,height=.44);ax[1].barh(i,round(c*24),color=B,height=.44)
    ax[1].text(round(c*24)-.6,i,str(round(c*24)),ha='right',va='center',color='white',fontweight='bold')
ax[0].set_xlim(38,100);ax[1].set_xticks([0,6,12,18,24])
key(fig,[(L,'s','Historical range'),(C,'s','Gene forecast'),(R,'D','Observed rate')]);save(fig,'Fig4')
fig=plt.figure(figsize=(10.4,4.7));a=fig.add_axes([0,0,1,1]);a.axis('off')
a.text(.04,.9,'Ranking and yield answer different questions',fontsize=22,fontweight='bold')
a.text(.04,.81,'Paired skin transcriptomes   /   five earlier studies and three psoriasis datasets',color=G,fontsize=13)
for i,(title,num,body) in enumerate([('Prioritization','21.5×','enrichment in the first 100\nranked genes in vitiligo'),('Replication count','899  vs  23','predicted and observed calls\non the same 4,447 genes'),('Decision under uncertainty','0  of  120','psoriasis assignments triggered\nthe interval adjustment')]):
    x=.04+i*.32;col=[B,R,C][i]
    a.add_line(Line2D([x,x+.28],[.71,.71],lw=3,color=col))
    a.text(x,.62,title,fontsize=12,fontweight='bold',color=col)
    a.text(x,.435,num,fontsize=26,color=col,fontweight='bold')
    a.text(x,.27,body,fontsize=11,linespacing=1.4)
a.text(.04,.10,'Specify the validation size and testing procedure before estimating yield.',fontsize=14,fontweight='bold')
a.text(.04,.03,'Vitiligo values refer to the first panel. Psoriasis assignments reuse participants.',fontsize=10,color=G)
save(fig,'Graphical_abstract')
