"""Auxiliary algebraic audits. Work from distributed, non-person-level inputs."""
import numpy as np,pandas as pd
from pathlib import Path as P
from transfer import old_allocations,persist
R=P('results');A=P('replay')
groups=[('244679','primary'),('283313','primary'),('306437M','mixed'),('306437P','psoriasis'),('306437A','atopic')]
def table(id,name):
 e,view=id
 idx=e[:6]
 t=pd.read_csv(R/(('mixed_' if e[6:] else 'transport_')+name+'.csv'),float_precision='round_trip')
 return t[t.view==view] if e[6:] else t[t.study==int(idx)]
def read(e):
 o=pd.read_csv(A/'origin.tsv.gz',sep='\t',float_precision='round_trip').to_numpy().T
 t=pd.read_csv(A/f'target{e}.tsv.gz',sep='\t')
 ix=t.row.to_numpy()-1
 v=t.drop(columns=['row']).to_numpy().T.astype(float).reshape(24,-1,len(t))
 assert len(np.unique(ix))==len(ix) and np.isin(v,[0,1]).all()
 return o[:14,:],o[14:,:],ix,v
def decomp(p,y):
 # For each observed panel and each pilot. E_g over genes is finite, no independence invoked.
 mu=p.mean(1,keepdims=True);r=y.mean(1,keepdims=True)
 cov=(p-mu)@(y-r).T/p.shape[1]
 spread=((p-mu)**2).mean();mismatch=((mu-r.T)**2).mean()
 neutral=(r*(1-r)).mean()
 total=neutral+mismatch+spread-2*cov.mean()
 return dict(twoCov=2*cov.mean(),spread=spread,mismatch=mismatch,oraclePrev=neutral,
             separation=2*cov.mean()-spread,impliedBrier=total,excessOverOraclePrev=total-neutral)
def bounds(f,s,ix,y):
 known=np.zeros(f.shape[1],bool);known[ix]=True
 hist=s.mean(1);hist=(hist.sum()-hist)/13
 out={}
 # Each row has one binary future event per panel, shared across all 14 pilot predictions.
 for label,c in [('loss',None),('gain',f.mean(1)),('gainHist',hist)]:
    z=(f**2).mean(0);w=((f-1)**2).mean(0)
    if c is not None:
        z=(c**2).mean()-z;w=((1-c)**2).mean()-w
    use=((1-y)*z[ix]+y*w[ix]).sum(1).mean()
    l=(use+np.minimum(z,w)[~known].sum())/len(z)
    h=(use+np.maximum(z,w)[~known].sum())/len(z)
    out.update({label+'Lo':l,label+'Hi':h})
 return out
def quadratic(q,m):
 t=old_allocations(q,m)
 c=t['positive'];v=t['split'].var(1);a=q[t['hold']]
 h1=a.mean(1);h2=(a*a).mean(1)
 for name,s in [('split',t['split']),('averaged',t['split'].mean(1,keepdims=True)),('raw',t['raw'][:,None])]:
    d=c-s.mean(1)
    b0=np.mean((s*s).mean(1)-c*c+2*d*h2);b1=-4*np.mean(d*h1);b2=2*np.mean(d)
    eq=lambda x:b0+b1*x+b2*x*x
    roots=sorted(float(z.real) for z in np.roots([b2,b1,b0]) if abs(z.imag)<1e-12 and 0<z.real<1)
    pts=[0,1]
    if abs(b2)>1e-15 and 0< -b1/(2*b2)<1:pts.append(-b1/(2*b2))
    lo=min(pts,key=eq);hi=max(pts,key=eq)
    for x in [0,.135,.5,.8,1,lo,hi]+roots:
        h=((a-x)**2).mean(1)
        direct=np.mean(((s-h[:,None])**2).mean(1)-(c-h)**2)
        assert abs(direct-eq(x))<2e-14
    yield dict(method=name,a=b0,b=b1,c=b2,xLow=lo,minimum=eq(lo),xHigh=hi,maximum=eq(hi),at0=eq(0),at1=eq(1),
                root1=roots[0] if roots else np.nan,root2=roots[1] if len(roots)>1 else np.nan,roleVariance=v.mean())
def main():
 decomposition=[];allbounds=[];rates=[];quadratics=[];cal=[];composition=[];stability=[]
 for id in groups:
    e,view=id
    f,s,ix,ys=read(e)
    p=f[:,ix];m=s[:,ix].mean(1)
    meta=dict(study=e[:6],view=view)
    z=table(id,'draws');a0=z.iloc[0]
    assert len(z)==24 and a0['draw']==1
    for j,y in enumerate(ys):
        v=decomp(p,y)
        assert abs(v['separation']-z.iloc[j].gainBrier)<1e-14
        assert abs(v['impliedBrier']-z.iloc[j].brier)<1e-14
        decomposition.append(dict(**meta,draw=j+1,**v))
        if j==0:
            bounds0=bounds(f,s,ix,y)
            if e[6:]=='':
                assert abs(bounds0['lossLo']-a0.fullBest)<1e-14 and abs(bounds0['lossHi']-a0.fullWorst)<1e-14
            allbounds.append(dict(**meta,mapped=len(ix),coverage=len(ix)/len(f[0]),**bounds0))
            b=np.minimum((p*10).astype(int),9)
            for k in range(10):
                sel=b==k
                if sel.any():
                    cal.append(dict(**meta,bin=k,encounters=int(sel.sum()),genes=int(sel.any(0).sum()),predicted=p[sel].mean(),observed=np.mean(y.mean(0)[None,:]*sel)*sel.size/sel.sum()))
    u=z.historyBrier-z.brier;g=z.gainBrier
    stability.append(dict(**meta,genes=len(ix),nPanels=ys.shape[1],historyRate=m.mean(),sourceP=p.mean(),sourceSD=p.mean(1).std(ddof=1),
        meanY=ys[0].mean(),firstBias=a0.bias,biasMin=z.bias.min(),biasMax=z.bias.max(),minY=z.meanY.min(),maxY=z.meanY.max(),gainFirst=g.iloc[0],gainMin=g.min(),gainMax=g.max(),
        wins=int((g>1e-14).sum()),gainMean=g.mean(),histGainFirst=u.iloc[0],histWins=int((u>1e-14).sum()),histGainMin=u.min(),histGainMax=u.max(),
        histRateMAE=a0.historyMAE,rateMAE=a0.rateMAE,rankLoss=a0.rankLoss,brier=a0.brier,constant=a0.constant,historyBrier=a0.historyBrier))
    if e[-1] in 'AP':continue
    curves=list(quadratic(p.mean(1),m))
    assert abs(curves[0]['a']-curves[1]['a']-curves[0]['roleVariance'])<1e-14
    if ys.shape[1]==2:
        tab=table(id,'risk')
    for v in curves:
        name=v['method']
        row=dict(**meta,**v)
        if ys.shape[1]==2:
            gap=tab['external_'+dict(split='sign_split',averaged='sign_averaged',raw='raw')[name]]-tab.external_positive
            for j,y in enumerate(ys):
                first,second=y.mean(1)
                g=v['a']+v['b']*(first+second)/2+v['c']*first*second
                assert abs(g-gap.iloc[j])<1e-13
            row.update(externalFirst=gap.iloc[0],externalWins=int((gap>1e-14).sum()),externalMin=gap.min(),externalMax=gap.max())
        quadratics.append(row)
    if ys.shape[1]==2:
        rates.append(dict(**meta,internal=tab.iloc[0].mean_internal_reference,external=tab.iloc[0].mean_external_reference,
            externalMin=tab.mean_external_reference.min(),externalMax=tab.mean_external_reference.max(),
            ratio=tab.iloc[0].mean_external_reference/tab.iloc[0].mean_internal_reference,
            crossGap=tab.external_delta.iloc[0],internalGap=tab.internal_delta.iloc[0]))
 for name,rows in [('brier_terms',decomposition),('support_bounds',allbounds),('target_risk',rates),('transport_polynomials',quadratics),('probability_bins',cal),('stability',stability)]:
    persist(pd.DataFrame(rows),name)
 print(pd.DataFrame(quadratics)[['study','method','minimum','maximum','root1','root2','externalFirst','externalWins']].round(7).to_string(index=False))
 print(pd.DataFrame(allbounds)[['study','view','gainLo','gainHi','gainHistLo','gainHistHi']].round(6).to_string(index=False))
if __name__=='__main__':main()
