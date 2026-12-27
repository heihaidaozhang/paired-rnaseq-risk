"""Post hoc validation failure analysis. Retain every locked fit and event.
Counts by panel are the minimal reusable input for this audit, without patient labels.
"""
from pathlib import Path as P
import pandas as pd,numpy as np
from score import fit,persist
from secondary import groups,read
from atopic import ad
keys=groups+[(e,'followup') for e in ad]
def extract():
 rows=[]
 source=np.load('source/frozen_predictions.npz')
 for key,name in keys:
    e=key[:6];pref=key[6:]
    _,_,si,ys=read(key)
    look=np.load(f'work/map{e}.npz')
    assert np.array_equal(si,look['si'])
    ti=look['ti'];sign=source['sg'][si];G=len(si)
    n,d=map(int,P('ext/'+e+'.cfg').read_text().split()[2:4])
    x=np.memmap(f'ext/{e}.bin',dtype='<i4',mode='r',shape=(2*n,d))
    m=np.loadtxt('exclude'+e+'.txt',int)-1
    path=np.load('work/design'+e+'.npz')[pref or 'A']
    for j,panels in enumerate(path):
        for k,who in enumerate(panels):
            tag=f'{pref}{j}Y{k}'
            q,v,z=fit(e,'bridge',tag)
            ok=P(f'fit/bridge{e}_{tag}_q.ok').read_text().split()
            assert len(who)==12 and len(np.unique(who))==12
            view=x[np.r_[who,who+n]].astype(float)
            depth0=view.sum(1)
            view[:,m]=0
            depth=view.sum(1)
            F=(view*1.e6>=depth[:,None]).sum(0)>=12
            assert F.sum()==int(ok[-2]) and (q<=.05).sum()==int(ok[-1])
            assert not F[m].any() and np.all(v[~F]==0)
            same=sign*v[ti]>0
            opp=sign*v[ti]<0
            eligible=F[ti];Q=q[ti]
            assert np.array_equal(same & (Q<=.05),ys[j,k])
            assert np.all((same|opp)<=eligible)
            assert np.all((Q<=.1)<=eligible)
            # Split the list into five disjoint categories, plus stricter and looser thresholds.
            counts=[(~eligible).sum(),(eligible&~same&~opp).sum(),opp.sum(),(same&(Q>.05)).sum(),(same&(Q<=.05)).sum()]
            assert sum(counts)==G
            item=dict(study=e,view=name,draw=j+1,panel=k+1,mapped=G,
                      minDepth=depth0.min(),medianDepth=np.median(depth0),maxDepth=depth0.max(),testedAll=F.sum(),hitsAll=(q<=.05).sum(),
                      filtered=counts[0],zero=counts[1],opposite=counts[2],sameNonsig=counts[3],sameSig=counts[4],
                      oppositeSig=(opp&(Q<=.05)).sum(),same01=(same&(Q<=.01)).sum(),same10=(same&(Q<=.10)).sum(),
                      medianAbsLogFC=np.median(abs(v[ti][eligible])),medianAlignedStat=np.median((sign*z[ti])[eligible]))
            rows.append(item)
    del x
 z=pd.DataFrame(rows)
 assert len(z)==312
 z.to_csv('replay/panel_counts.csv',index=False,float_format='%.17g',lineterminator='\n')
def report():
 x=pd.read_csv('replay/panel_counts.csv',float_precision='round_trip')
 panel=[];summary=[]
 for key,name in keys:
    e=int(key[:6]);_,_,si,y=read(key)
    a=x[(x.study==e)&(x.view==name)].copy()
    assert len(a)==np.prod(y.shape[:2]) and (a.mapped==len(si)).all()
    assert np.array_equal(a.sameSig.to_numpy(),y.sum(2).reshape(-1))
    assert (a.mapped==a[['filtered','zero','opposite','sameNonsig','sameSig']].sum(1)).all()
    assert (a.same01<=a.sameSig).all() and (a.sameSig<=a.same10).all()
    for col in ['filtered','opposite','sameNonsig','sameSig','same01','same10','oppositeSig','zero']:
        a[col+'Rate']=a[col]/a.mapped
    a['concordance']=(a.sameSig+a.sameNonsig)/a.mapped
    a['givenSame']=a.sameSig/(a.sameSig+a.sameNonsig)
    a['zeroEvents']=a.sameSig==0
    panel.append(a)
    first=a[a.draw==1]
    z=dict(study=e,view=name,panels=len(first),mapped=len(si),allPanels=len(a),emptyAll=int(a.zeroEvents.sum()))
    for c in ['minDepth','medianDepth','maxDepth','testedAll','hitsAll','filteredRate','zeroRate','concordance','oppositeRate','sameNonsigRate','sameSigRate','oppositeSigRate','same01Rate','same10Rate','givenSame','medianAbsLogFC','medianAlignedStat']:
        z[c]=first[c].mean()
    z['minDepth']=first.minDepth.min();z['maxDepth']=first.maxDepth.max()
    z.update(lowConcordance=a.concordance.min(),highConcordance=a.concordance.max(),lowSame=a.sameSigRate.min(),highSame=a.sameSigRate.max())
    summary.append(z)
 df=pd.DataFrame(summary)
 assert np.max(abs(df.filteredRate+df.zeroRate+df.oppositeRate+df.concordance-1))<1e-13
 persist(df,'skin_event_summary')
 persist(pd.concat(panel,ignore_index=True),'skin_event_panels')
 print(df[['study','view','filteredRate','concordance','sameSigRate','oppositeSigRate','same10Rate','emptyAll']].round(5).to_string(index=False))
if __name__=='__main__':extract();report()
