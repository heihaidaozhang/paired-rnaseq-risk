"""Re-evaluate all mapped assignments of the targeted robustness study.
Input contains only panel-level binary gene calls and checksums. No training.
"""
from pathlib import Path as P
from itertools import combinations
import numpy as np,pandas as pd
from scipy.stats import binomtest,rankdata
from panel_engine import schedule
from score import score_predictions,persist,TOL
from secondary import read
import swaps

def edges(A,flag,margin,first):
 # Each edge has one shared face of size 11. Count discordant pairs in each 7-clique.
 assert A.shape==(18564,12) and np.array_equal(A,np.sort(A,axis=1))
 index=np.sum(1<<A.astype(int),axis=1);assert len(np.unique(index))==len(A)
 full=np.full(1<<18,-1,dtype=int);full[index]=np.arange(len(index))
 face=(index[:,None]^(1<<A.astype(int))).ravel()
 cnt=np.bincount(face,minlength=len(full));on=cnt>0
 assert np.sum(on)==31824 and np.all(cnt[on]==7)
 good=np.bincount(face,weights=np.repeat(flag.astype(int),12),minlength=len(full))
 crossing=int(good@(cnt-good))
 # Independent directed traversal by replacing every selected position.
 flips=np.zeros(len(index),int);dists=[];total=0;oneWay=0
 for i in range(18):
    for j in range(i):
        src=np.flatnonzero(((index>>i)&1) & (1-((index>>j)&1)))
        dst=full[index[src]^(1<<i)^(1<<j)]
        assert np.all(dst>=0)
        n=flag[src]!=flag[dst]
        flips[src]+=n;flips[dst]+=n;total+=len(src)
        oneWay+=n.sum()
        dists.append(np.abs(margin[src]-margin[dst]))
 assert total==668304 and crossing==oneWay==sum(flips[flag])==sum(flips[~flag])
 omit=np.array([flag[(index&(1<<i))==0].mean() for i in range(18)])
 assert abs(flag.mean()-omit.mean())<1e-13
 slot=full[np.sum(1<<np.asarray(first,dtype=int))]
 assert 0<=slot<len(index)
 def cond(yes):return crossing/(72*sum(yes)) if sum(yes) else np.nan
 dist=np.concatenate(dists)
 return dict(study=283313,panels=len(A),neighbors=72,edges=total,crossing=crossing,crossFraction=crossing/total,
    lossGivenWin=cond(flag),winGivenLoss=cond(~flag),firstChanges=flips[slot],alwaysSame=int(sum(flips==0)),
    medianAbsStep=np.median(dist),maxAbsStep=dist.max(),omitMin=omit.min(),omitMax=omit.max(),omittedPanels=6188)
def panel_scores(p,lab,bits):
 chunks=[]
 M=lab.mean(axis=1)
 H=(M.sum()-M)/13
 for i in range(0,len(bits),128):
    y=np.unpackbits(bits[i:i+128],axis=1,count=p.shape[1]).astype(float)
    r=swaps.unit(p,lab,y)
    if i==0 or i+128>=len(bits):
        for k in (0,len(y)-1):
            check=score_predictions(p,y[[k]],False,H)
            for c,v in r.items():assert np.isclose(v[k],check[c],atol=1e-13,rtol=0,equal_nan=True),c
    chunks.append(pd.DataFrame(r))
 return pd.concat(chunks,ignore_index=True)
def verify_overlaps(e,A,bits,sg,y):
 x={tuple(row):i for i,row in enumerate(A)}
 s=np.load(f'work/design{e}.npz')['A']
 known={}
 for v,w in zip(s.reshape(-1,12),y.reshape(-1,y.shape[-1])):
    known[tuple(sorted(v))]=np.packbits(w.astype('uint8'))
 local=np.load(f'replay/swap{e}.npz')['y']
 for (_,v),a in zip(swaps.layout(e)[0],local):
    t=tuple(v)
    if t in known:assert np.array_equal(known[t],a)
    known[t]=a
 match=list(set(known)&set(x))
 if e=='283313':assert len(match)==len(known)
 for t in match:assert np.array_equal(bits[x[t]],known[t])
 dup=0
 for i,row in enumerate(A):
    j=x[tuple(row)]
    if j!=i:
        dup+=1;assert np.array_equal(bits[i],bits[j]) and np.array_equal(sg[i],sg[j])
 return len(match),dup
def report():
 prot=pd.read_csv('results/transfer_summary.csv',float_precision='round_trip')
 sums=[];intervals=[];dists=[];graph=[]
 for e in ['244679','283313']:
    a=np.load('replay/pools'+e+'.npz');packed=a['event'];sg=a['sha'];A=schedule(e)
    first=prot[prot.study==int(e)].iloc[0]
    p,h,si,y=read(e);p=p[:,si];h=h[:,si];k=int(first.panels)
    assert packed.shape==(len(A),(len(si)+7)//8) and sg.shape==(len(A),32)
    common,dup=verify_overlaps(e,A,packed,sg,y)
    raw=panel_scores(p,h,packed)
    raw['bias']=p.mean()-raw.meanY
    raw['gainBrier']=raw.constant-raw.brier
    raw['gainHistory']=raw.historyBrier-raw.brier
    raw['fullBiasLower']=read(e)[0].mean()-(raw.meanY*len(si)+5141-len(si))/5141
    raw['fullBiasUpper']=read(e)[0].mean()-raw.meanY*len(si)/5141
    v=raw.groupby(np.arange(len(A))//k).mean()
    assert len(v)==(18564 if k==1 else 512)
    win=(v.gainBrier>TOL).to_numpy()
    N=len(win);W=int(win.sum())
    e0=len(v[v.gainBrier<=first.gainBrier+TOL])
    s=dict(study=e,design='complete' if k==1 else 'sample',assignments=N,perAssignment=k,sharedPanels=common,duplicatePanels=dup,
       firstGain=first.gainBrier,atOrBelowFirst=e0,fractionAtOrBelow=e0/N,favorable=W,winProbability=W/N,negative=int((v.gainBrier< -TOL).sum()),
       ties=int((v.gainBrier.abs()<=TOL).sum()),historyWins=int((v.gainHistory>TOL).sum()),historyLosses=int((v.gainHistory< -TOL).sum()),
       underestimate=int((v.bias < -TOL).sum()),overestimate=int((v.bias>TOL).sum()),underForAllLabels=int((v.fullBiasUpper< -TOL).sum()),
       invalidRankPanels=int(raw.rankLoss.isna().sum()),mcLo=np.nan,mcHi=np.nan)
    if k==2:
        ci=binomtest(W,N).proportion_ci(.95,method='exact');s.update(mcLo=ci.low,mcHi=ci.high)
    else:
        slots=np.load('work/design283313.npz')['A'][0,0]
        link=edges(A,win,v.gainBrier.to_numpy(),slots);graph.append(link)
        near=pd.read_csv('results/swap_summary.csv')
        row=near[(near.study==283313)&(near.kind=='all')].iloc[0]
        assert link['firstChanges']==72-row.gainBrierPositive
        q=tuple(sorted(slots))
        i=next(j for j,u in enumerate(A) if q==tuple(u))
        assert max(abs(v[u].iat[i]-first[u]) for u in ['meanY','gainBrier','rateMAE','historyBrier','rankLoss'])<1e-13
    assert W+s['negative']+s['ties']==N
    sums.append(s)
    for col in v:
        d=v[col].dropna()
        lo,hi=np.quantile(d,[.10,.90])
        intervals.append(dict(study=e,quantity=col,n=len(d),minimum=d.min(),p10=lo,median=d.median(),p90=hi,maximum=d.max(),mean=d.mean()))
    # Empirical distribution with no panel keys or paired identities.
    for col in ['gainBrier','gainHistory','bias','brier','rankLoss','rateMAE','meanY']:
        d=v[col].dropna()
        z=np.quantile(d,np.arange(101)/100)
        dists.extend(dict(study=e,quantity=col,percentile=i,value=x) for i,x in enumerate(z))
 for f,rows in [('pool_decisions',sums),('pool_scores',intervals),('pool_graph',graph),('pool_centiles',dists)]:
    persist(pd.DataFrame(rows),f)
 print(pd.DataFrame(sums).T.to_string());print(graph)
if __name__=='__main__':report()
