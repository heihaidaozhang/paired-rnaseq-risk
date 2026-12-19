"""Vector figures. Requires the result tables. The original scatter plot is in the original archive."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.ticker import MaxNLocator
import numpy as np,pandas as pd
from pathlib import Path
target=Path('figures');target.mkdir(exist_ok=True)
blue='#193B59';teal='#00756B';rust='#B4491D';slate='#506479';amber='#AF6C16'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#8495A2','axes.labelcolor':blue,'xtick.color':slate,'ytick.color':slate,'xtick.labelsize':7,'ytick.labelsize':7,'text.color':blue,'axes.titlecolor':blue})
names={154200:'Skin',190923:'ECHO',201284:'Prostate',96783:'URECA',181143:'Blood',292059:'Nasal',93326:'Pancreas',150961:'Colitis'}
def output(fig,j):
    fig.savefig(target/f'Figure{j}.pdf',metadata=dict(CreationDate=None));plt.close(fig)
def read(n):return pd.read_csv('results/'+n+'.csv')
def flow():
    f=plt.figure(figsize=(170/25.4,133/25.4));a=f.add_axes([0,0,1,1]);a.axis('off')
    def label(x,y,s,**kw):a.text(x,y,s,ha='center',va='center',**kw)
    def box(x,y,w,h,title,s,c=blue):
        a.add_patch(FancyBboxPatch((x,y),w,h,boxstyle='round,pad=.004,rounding_size=.012',lw=.8,edgecolor=c,facecolor=c+'09'))
        label(x+w/2,y+h-.032,title,weight='bold',color=c,fontsize=8.3)
        label(x+w/2,y+(h-.045)/2,s,fontsize=7.7,linespacing=1.32)
    def arrow(x,start,end):a.annotate('',(x,end),(x,start),arrowprops=dict(arrowstyle='-|>',lw=1,color=slate,shrinkA=1,shrinkB=1))
    box(.012,.811,.31,.17,'Original  /  667 pairs','Skin and ECHO as co-primary\nProstate as secondary\nURECA as an extension')
    box(.345,.811,.31,.17,'First follow-up  /  285','Blood and nasal samples\nFour partitions per study\nNo fallback list',teal)
    box(.678,.811,.31,.17,'Second follow-up  /  136','Pancreas and colitis\nEight partitions per study\nNo fallback list',teal)
    for x in [.166,.50,.834]:arrow(x,.807,.76)
    box(.012,.64,.976,.112,'Discovery  /  12 pairs','Freeze the directional list. Record empty lists and stop scoring the primary target if empty.')
    arrow(.5,.636,.592)
    box(.012,.465,.976,.12,'Validation  /  disjoint blocks of 12 pairs','Pilot forecast uses discovery and the first six pairs. The outcome uses the entire block.\nCross each forecast with other blocks and set incomplete blocks aside.')
    for x in [.25,.75]:arrow(x,.46,.41)
    box(.012,.212,.476,.19,'Two-block comparison','Score all pairs of blocks against their\ndisjoint complements. Check sensitivity to\nthresholds and calibration.')
    box(.512,.212,.476,.19,'Equal budgets  /  6, 8 or 10 blocks','Reserve at least two further blocks as reference.\nUse the budget directly, split it once or\naverage the estimates across all splits.',teal)
    box(.012,.022,.976,.15,'Patient sensitivity  /  original archives','Repartition the full skin and prostate archives 50 times each. In skin, resample 48 validation pairs\nwith replacement and separately replace each position with a distinct unused donor.',rust)
    output(f,1)
def budget():
    data=read('budget_summary').query("b==6")
    f,axs=plt.subplots(2,2,figsize=(170/25.4,126/25.4))
    f.subplots_adjust(left=.215,right=.96,bottom=.135,top=.93,hspace=.43,wspace=.23)
    keys=['raw','signed','positive','half','zero','pilotVariance','weight_split','weight_averaged','sign_split','sign_averaged']
    labs=['Raw','Signed','Projected','Half','Zero risk','Pilot variance','Weight, single','Weight, averaged','Sign, single','Sign, averaged']
    for j,(ax,e) in enumerate(zip(axs.flat,[154200,201284,96783,181143])):
        x=data[data.study==e].set_index('rule').loc[keys].loss*1000
        ax.set_title('ABCD'[j]+'   '+names[e],loc='left',weight='bold',fontsize=9)
        ax.set_xscale('log')
        ax.set_xlim(.04,100);ax.set_xticks([.1,1,10,100],['0.1','1','10','100'])
        ax.set_yticks(np.arange(10),labs if j%2==0 else ['']*10)
        ax.set_ylim(9.7,-.7);ax.grid(axis='x',lw=.4,color='#D4DCE0')
        for k,val in enumerate(x):
            col=blue if k<6 else rust if k%2==0 else teal
            ax.scatter(val,k,s=24,marker='o' if k<6 else 'D' if k%2==0 else 's',color=col,zorder=4)
        for k in [6,8]:ax.plot(x.iloc[k:k+2].values,[k,k+1],color=slate,linewidth=.8)
        ax.axhline(5.5,color=slate,lw=.6,ls=':')
    f.text(.56,.032,'Mean squared disagreement × 1,000  (log scale, lower is better)',ha='center',weight='bold')
    output(f,3)
def cells():
    data=read('matched').query("role=='fresh'")
    f,axes=plt.subplots(2,3,figsize=(170/25.4,104/25.4))
    f.subplots_adjust(left=.115,right=.98,bottom=.202,top=.91,hspace=.54,wspace=.20)
    cmap=mpl.colors.LinearSegmentedColormap.from_list('gain',[rust,'#f9f8f5',teal])
    sel=data[data.model.isin(['QL','logistic05','logistic'])]
    for i,e in enumerate([154200,201284]):
        t=sel[sel.study==e]
        limit=max(1,np.max(np.abs(t.gain))*1000)
        for j,(m,title) in enumerate(zip(['QL','logistic05','logistic'],['Original','Calibrated at 0.05','Threshold-specific'])):
            a=axes[i,j]
            v=t[t.model==m].pivot(index='selection',columns='validation',values='gain')*1e3
            a.imshow(v,cmap=cmap,vmin=-limit,vmax=limit,aspect='auto',interpolation='none')
            a.set_xticks(range(3),['0.01','0.05','0.10']);a.set_yticks(range(3),['0.01','0.05','0.10'] if j==0 else ['','',''])
            if j==0:a.set_ylabel(names[e]+'  /  '+str(int(t.eligible.iloc[0]))+' draws',weight='bold',labelpad=5)
            a.set_title('ABCDEF'[3*i+j]+'   '+title,loc='left',fontsize=8,weight='bold')
            for (r,c),x in np.ndenumerate(v.to_numpy()):
                a.text(c,r,f'{x:.1f}'.replace('-','−'),ha='center',va='center',color='white' if abs(x)>.68*limit else blue,weight='bold')
    f.text(.55,.088,'Validation BH threshold  (columns)      Discovery BH threshold  (rows)',ha='center',weight='bold')
    f.text(.55,.024,'Orange indicates harm. Green indicates benefit. Colour intensity is scaled within study.',ha='center',fontsize=7)
    output(f,5)
def surface():
    data=read('surface')
    f,axes=plt.subplots(2,3,figsize=(170/25.4,106/25.4))
    f.subplots_adjust(left=.11,right=.955,bottom=.2,top=.92,hspace=.42,wspace=.22)
    for i,e in enumerate([154200,201284]):
        sub=data[data.study==e]
        for j,v in enumerate([.01,.05,.10]):
            a=axes[i,j];q=sub[sub.validation==v].pivot(index='slope',columns='intercept',values='gain')
            x,y,z=q.columns.to_numpy(),q.index.to_numpy(),q.to_numpy()
            a.contourf(x,y,z,levels=[-1,0,1],colors=['#F4DAD1','#A3D9CF'])
            if z.min()<0<z.max():a.contour(x,y,z,levels=[0],colors=slate,linewidths=1.1)
            a.plot(0,1,marker='*',color=blue,ms=9)
            a.set_title('ABCDEF'[3*i+j]+f'   Validation {v:.2f}',loc='left',weight='bold',fontsize=8)
            a.set_yticks([.25,1,2],['0.25','1','2'] if j==0 else ['','',''])
            a.set_xticks([-3,0,3]);a.set_ylim(.25,2)
            if j==0:a.set_ylabel(names[e]+'  /  slope',weight='bold')
    f.text(.54,.091,'Logit intercept shift',ha='center',weight='bold')
    f.text(.54,.025,'Orange indicates negative gain. Green indicates positive gain. Stars show the original forecast.',ha='center',fontsize=7)
    output(f,6)
def boot():
    f,axes=plt.subplots(2,1,figsize=(170/25.4,110/25.4))
    f.subplots_adjust(left=.155,right=.954,bottom=.14,top=.92,hspace=.63)
    d=read('bootstrap');s=read('replacement')
    a=axes[0];a.set_title('A   Resample 48 patient pairs with replacement',loc='left',weight='bold',fontsize=9)
    x=d.direct.iloc[1:].to_numpy()*1000
    a.hist(x,bins=18,color=teal,edgecolor='white',linewidth=.6)
    a.axvline(d.direct.iloc[0]*1000,lw=1.2,ls='--',color=rust)
    a.set_ylabel('Replicates');a.set_xlabel('Gain × 1,000')
    a=axes[1];a.set_title('B   Replace one patient at a time, preserving disjoint blocks',loc='left',weight='bold',fontsize=9)
    for i in [1,0]:
        v=s[s.inPilot==i]
        a.scatter(v.position,v.gain*1000,color=teal if i else blue,s=15,marker='o' if i else 's')
    for j in range(1,4):a.axvline(j*12+.5,c=slate,lw=.55,ls=':')
    a.axhline(d.direct.iloc[0]*1000,lw=1.2,ls='--',color=rust)
    a.set_xticks([1,6,12,18,24,30,36,42,48]);a.set_xlabel('Position in the original four blocks');a.set_ylabel('Gain × 1,000')
    output(f,7)

def influence():
    d=read('influence').query("study==201284 and validation==.01")
    g=d.nlargest(1,'gain').iloc[0]
    f,ax=plt.subplots(2,1,figsize=(170/25.4,106/25.4))
    f.subplots_adjust(left=.13,right=.965,bottom=.14,top=.925,hspace=.74)
    for j,a in enumerate(ax):
        col='gain' if j==0 else 'leaveOneMean'
        a.axhline(0,c=slate,ls=':',lw=.9)
        for ok,c,mark,label in [(True,blue,'o','Eligible at all thresholds'),(False,rust,'^','Other eligible lists')]:
            t=d[d.allLists==ok]
            a.scatter(t.rows,t[col]*1000,s=25,c=c,marker=mark,label=label,lw=.45,edgecolors='white',zorder=4)
        a.set_xscale('log');a.margins(.055,.14)
        a.set_title(['A   Gain by discovery list size','B   Mean gain after omitting each draw'][j],loc='left',fontsize=9,weight='bold')
        a.set_ylabel('Gain × 1,000')
        if j==0:
            a.annotate('One row, outcomes 1 / 1 / 0 / 0',(g.rows,g.gain*1000),(.23,.8),textcoords='axes fraction',arrowprops=dict(arrowstyle='->',color=slate,lw=.7),fontsize=7)
            a.legend(loc='upper right',fontsize=7,frameon=False)
        else:
            a.axhline(1000*d.gain.mean(),c=teal,lw=1.2,ls='--')
            a.set_xlabel('Discovery rows in the omitted draw  (log scale)')
            a.annotate('Omitting this draw changes the sign',(g.rows,g.leaveOneMean*1000),(.29,.17),textcoords='axes fraction',arrowprops=dict(arrowstyle='->',color=slate,lw=.7),fontsize=7)
    output(f,4)


if __name__=='__main__':flow();budget();influence();cells();surface();boot()

