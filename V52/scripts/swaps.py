"""Post hoc, exhaustive one-exchange neighborhoods of the first target assignments.
Use the fixed analysis designs. No outcome is used to choose any exchange.
"""
from pathlib import Path as P
from itertools import combinations
import numpy as np,pandas as pd,sys
from score import persist,fit,score_predictions,TOL
from seal import stamp,seal,check
from jobs51 import write
from compute import fits
from skin_diagnostics import keys
from secondary import read
from scipy.stats import rankdata
studies=list(dict.fromkeys(k[:6] for k,name in keys))
def layout(e):
 designs=np.load(f'work/design{e}.npz')
 n=int(P('ext/'+e+'.cfg').read_text().split()[2])
 seen={};views={}
 def idx(ids):
    sig=tuple(sorted(int(i) for i in ids))
    assert len(sig)==len(set(sig))==12 and min(sig)>=0 and max(sig)<n
    if sig not in seen:seen[sig]=len(seen)
    return seen[sig]
 for key,name in keys:
    if key[:6]!=e:continue
    pref=key[6:] or 'A';a=designs[pref]
    full=np.unique(a)
    assert len(full)==({'P':20,'A':13}[pref] if e=='306437' and pref!='M' else n)
    first=a[0];b=len(first)
    assert b==len(full)//12
    unused=np.setdiff1d(full,first)
    stats=[]
    def add(kind,panels):
        assert panels.shape==first.shape and len(np.unique(panels))==b*12
        tags=[-j-1 if set(v)==set(first[j]) else idx(v) for j,v in enumerate(panels)]
        stats.append((kind,tags))
    add('first',first)
    for j in range(b):
        for u in range(12):
            for v in unused:
                xx=first.copy();xx[j,u]=v
                add('spare',xx)
    for j,k in combinations(range(b),2):
        for u in range(12):
            for v in range(12):
                xx=first.copy();xx[j,u],xx[k,v]=first[k,v],first[j,u]
                add('between',xx)
    assert len(stats)==1+b*12*len(unused)+b*(b-1)*72
    assert len({tuple(tags) for _,tags in stats})==len(stats)
    views[key]=(name,stats)
 return [(f'Y{i}',np.array(v)) for v,i in seen.items()],views
def init():
 paths=[P('plan/Swaps.md'),P('plan/Boundary.sha256'),P('plan/Atopic.sha256'),P('scripts/swaps.py'),P('plan/Swaps.utc')]
 assert not any(P('fit').glob('swap*.ok')) and not P('plan/Swaps.sha256').exists()
 swaps=0;cnt=0
 for e in studies:
    tasks,v=layout(e);write('swap',e,tasks)
    paths+=[P(f'ext/swap{e}.txt'),P(f'work/design{e}.npz')]
    swaps+=sum(len(t)-1 for name,t in v.values());cnt+=len(tasks)
    print(e,len(tasks),{name:len(t)-1 for name,t in v.values()})
 assert swaps==1632
 print('swaps',swaps,'new assay jobs',cnt)
 P('plan/Swaps.utc').write_text(stamp())
 seal(paths,'plan/Swaps.sha256')
def collect(e):
 S=np.load('source/frozen_predictions.npz');L=np.load('work/map'+e+'.npz')
 si,ti=L['si'],L['ti'];sg=S['sg'][si]
 assert np.array_equal(S['symbol'][si],np.load('work/symbol'+e+'.npy')[ti])
 jobs,_=layout(e)
 coding=P(f'ext/swap{e}.txt').read_text().splitlines()
 assert len(coding)==len(jobs)
 v=[]
 for (tag,p),s in zip(jobs,coding):
    assert s.split()[0]==tag and np.array_equal(np.array(s.split()[1:],dtype=int)-1,p)
    r=fit(e,'swap',tag)
    v.append((r[0,ti]<=.05)&(sg*r[1,ti]>0))
 y=np.asarray(v,dtype=np.uint8)
 np.savez_compressed('replay/swap'+e+'.npz',si=si,y=np.packbits(y,axis=1))
def refit(workers):
 for e in studies:
    fits('swap',e,workers,'q')
    collect(e)
def unit(x,l,Y):
 n=x.shape[1];nr=Y.sum(1);r=nr/n;p=x.mean(1)
 hist=l.mean(1);h=(hist.sum()-hist)/13
 def flat(v):return np.mean(v*v)+r*(1-2*v.mean())
 brier=np.mean(x*x)+r-2*(Y@x.mean(0))/n
 ranks=rankdata(x,axis=1).mean(0)
 rank=np.full(len(Y),np.nan)
 use=(nr>0)&(nr<n)
 rank[use]=1-(Y[use]@ranks-nr[use]*(nr[use]+1)/2)/(nr[use]*(n-nr[use]))
 return dict(meanY=r,brier=brier,constant=flat(p),historyBrier=flat(h),rankLoss=rank,rateMAE=np.abs(p-r[:,None]).mean(1))
def report():
 rows=[];summary=[]
 base=pd.read_csv('results/transfer_summary.csv',float_precision='round_trip')
 for e in studies:
    m=np.load('replay/swap'+e+'.npz')
    tasks,layout0=layout(e)
    Y=np.unpackbits(m['y'],count=len(m['si']),axis=1).astype(float)
    assert len(Y)==len(tasks)
    for key,(name,stats) in layout0.items():
        f,s,si,out=read(key)
        assert np.array_equal(m['si'],si)
        X=f[:,si];lab=s[:,si]
        U=np.row_stack([Y,out[0,::-1]])
        q=unit(X,lab,U)
        ref=base[(base.view==name)&(base.study==int(e))].iloc[0]
        data=[]
        for k,(kind,slots) in enumerate(stats):
            r={v:np.nanmean(a[slots]) if np.any(np.isfinite(a[slots])) else np.nan for v,a in q.items()}
            r.update(bias=X.mean()-r['meanY'],gainBrier=r['constant']-r['brier'],
                 gainHistory=r['historyBrier']-r['brier'],validRank=int(np.isfinite(q['rankLoss'][slots]).sum()*14))
            if k==0:
                assert max(abs(ref[v]-r[v]) for v in r if v!='gainHistory')<1e-13
                assert abs(r['gainHistory']-ref.histGain)<1e-13
                assert np.array_equal(U[slots],out[0])
            if k in (0,1,len(stats)-1):
                b=lab.mean(1);h=(b.sum()-b)/13
                test=score_predictions(X,U[slots],False,h)
                for v in r:
                    if v=='gainHistory':continue
                    assert abs(r[v]-test[v])<1e-13 or (np.isnan(test[v]) and np.isnan(r[v]))
            data.append(dict(study=e,view=name,change=k,kind=kind,**r))
        rows+=data
        z=pd.DataFrame(data);t=z.iloc[0]
        for kind in ['all','spare','between']:
            a=z.iloc[1:] if kind=='all' else z[z.kind==kind]
            if not len(a):continue
            r=dict(study=e,view=name,kind=kind,n=len(a))
            for v in ['meanY','bias','brier','gainBrier','gainHistory','rateMAE','rankLoss']:
                r.update({v+'First':t[v],v+'Min':a[v].min(),v+'Max':a[v].max(),v+'Median':a[v].median(),v+'MaxChange':(a[v]-t[v]).abs().max()})
            for v in ['bias','gainBrier','gainHistory']:
                r.update({v+'Positive':int((a[v]>TOL).sum()),v+'Reversals':int((a[v]<-TOL).sum() if t[v]>TOL else (a[v]>TOL).sum() if t[v]<-TOL else 0)})
            r['noRank']=int((a.validRank==0).sum())
            summary.append(r)
 z=pd.DataFrame(rows);a=pd.DataFrame(summary)
 assert len(z)==1640 and a[a.kind=='all'].n.sum()==1632
 persist(z,'swap_draws');persist(a,'swap_summary')
 print(a[a.kind=='all'][['study','view','n','meanYMaxChange','biasReversals','gainBrierReversals','gainHistoryReversals']].round(4).to_string(index=False))
if __name__=='__main__':
 if sys.argv[1]=='lock':init()
 elif sys.argv[1]=='run':
    check('plan/Swaps.sha256')
    refit(int(sys.argv[2]));report()
    check('plan/Swaps.sha256')
 else:report()
