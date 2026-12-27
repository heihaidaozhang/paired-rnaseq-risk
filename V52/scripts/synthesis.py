"""Integrate study-level outcomes without pooling or changing any locked score.
All diagnostics operate on anonymous features and averages only.
"""
from pathlib import Path as P
from score import persist,score_predictions,TOL,cohorts,targets
import pandas as pd,numpy as np
from secondary import groups,read,decomp,bounds
from atopic import ad
import exact_examples,skin_diagnostics,boundary
views=groups+[(e,'followup') for e in ad]
def table(x):
 return pd.read_csv(f'results/{x}.csv',float_precision='round_trip')
def extend():
 ranges=[];whole=[];cal=[];curves=[];risk=[];comp=[];total=[]
 common=np.arange(5141)
 for e,name in views:
    common=np.intersect1d(common,read(e)[2])
 for e,name in views:
    study=int(e[:6])
    src,lab,ix,out=read(e);p=src[:,ix];y=lab[:,ix];n=out.shape[1]
    part='ad' if e in ad else ('transport' if e in targets else 'mixed')
    first=dict(study=study,view=name,section=part)
    def rows(k):
        t=table(part+'_'+k)
        if part=='mixed':t=t[t.view==name]
        return t[t.study==study]
    ref=rows('draws').reset_index(drop=True)
    assert (ref.draw==np.arange(1,25)).all()
    # Positions in the study-specific vector that refer to the common source genes.
    lookup={g:i for i,g in enumerate(ix)}
    hit=np.array([lookup[g] for g in common])
    assert np.array_equal(ix[hit],common)
    for support,pos in [('native',np.arange(len(ix))),('shared',hit)]:
        A=p[:,pos];B=y[:,pos];M=B.mean(1)
        hist=(M.sum()-M)/13
        empirical=(B.sum(0,keepdims=True)-B)/13
        avg=A.mean(0,keepdims=True)
        removable=A.var(0).mean()
        for j,u in enumerate(out):
            Y=u[:,pos]
            v=score_predictions(A,Y,False,hist)
            z=score_predictions(empirical,Y,False)
            ensemble=score_predictions(avg,Y,False)
            assert abs(v['brier']-ensemble['brier']-removable)<1e-13
            assert abs(z['constant']-v['historyBrier'])<1e-13
            if support=='native':
                assert max(abs(v[k]-ref.iloc[j][k]) for k in v)<1e-12
            row=dict(**first,support=support,genes=len(pos),panels=n,draw=j+1,**v,
                     gainHistory=v['historyBrier']-v['brier'],empirical=z['brier'],
                     empiricalRank=z['rankLoss'],gainEmpirical=z['brier']-v['brier'],
                     ensemble=ensemble['brier'],ensembleRank=ensemble['rankLoss'],
                     pilotVariance=removable,ensembleVsEmpirical=z['brier']-ensemble['brier'])
            comp.append(row)
            if j==0:total.append(row)
    base=dict(**first,mapped=len(ix),coverage=len(ix)/5141,panels=n,historyRate=y.mean())
    r=ref.iloc[0].to_dict()
    r={k:r[k] for k in ('meanP','meanY','bias','brier','constant','gainBrier','rankLoss','rateMAE','historyBrier','historyMAE','comparisons','validRank')}
    r['histGain']=r['historyBrier']-r['brier']
    for col,v in [('bias',ref.bias),('gain',ref.gainBrier),('hist',ref.historyBrier-ref.brier),('y',ref.meanY)]:
        r.update({col+'Pos':int((v>TOL).sum()),col+'Min':v.min(),col+'Max':v.max(),col+'Median':v.median()})
    ranges.append(dict(**base,**r))
    terms=decomp(p,out[0])
    assert abs(terms['impliedBrier']-r['brier'])<1e-12
    assert abs(terms['separation']-r['gainBrier'])<1e-12
    whole.append(dict(**base,**terms,**bounds(src,lab,ix,out[0])))
    for k in range(10):
        pilot,feature=np.where(np.minimum((p*10).astype(int),9)==k)
        if len(feature):
            cal.append(dict(**first,bin=k,encounters=len(pilot),genes=len(np.unique(feature)),predicted=p[pilot,feature].mean(),observed=out[0][:,feature].mean()))
    if name in ('psoriasis','atopic'):continue
    curves0=table('ad_curves' if e in ad else 'transport_polynomials')
    if n>=2:
        q=rows('risk')
        assert len(q)==24
        if e in ad:
            internal=q.internal;external=q.external
            gaps={k:q[k+'Gap'] for k in ('split','averaged','raw')}
        else:
            internal=q.mean_internal_reference;external=q.mean_external_reference
            gaps={k:q['external_'+v]-q.external_positive for k,v in [('split','sign_split'),('averaged','sign_averaged'),('raw','raw')]}
        from transfer import old_allocations
        saved=old_allocations(p.mean(1),y.mean(1))
        ref0=saved['H0'];baseLoss=(saved['positive']-ref0)**2
        assert abs(np.mean(ref0)-internal.iloc[0])<1e-12
        risk.append(dict(**base,internal=internal.iloc[0],external=external.iloc[0],externalMin=external.min(),externalMax=external.max(),
                         splitIn=np.mean(((saved['split']-ref0[:,None])**2).mean(1)-baseLoss),
                         rawIn=np.mean((saved['raw']-ref0)**2-baseLoss),
                         averagedIn=np.mean((saved['split'].mean(1)-ref0)**2-baseLoss),
                         **{k+'Gap':v.iloc[0] for k,v in gaps.items()}))
    for _,v in curves0[curves0.study==study].iterrows():
        d={k:v[k] for k in ['method','a','b','c','xLow','xHigh','minimum','maximum','root1','root2','roleVariance']}
        if n>=2:
            rate=out.mean(2)
            cross=rate[:,np.triu_indices(n,1)[0]]*rate[:,np.triu_indices(n,1)[1]]
            z=d['a']+d['b']*rate.mean(1)+d['c']*cross.mean(1)
            g=gaps[d['method']].to_numpy()
            assert max(abs(z-g))<1e-12
            d.update(firstGap=g[0],winCount=int((g>TOL).sum()),minGap=g.min(),maxGap=g.max())
        curves.append(dict(**base,**d))
 for f,v in [('transfer_summary',ranges),('transfer_support',whole),('transfer_bins',cal),('rate_curves',curves),('external_reference',risk),
             ('comparator_draws',comp),('comparator_first',total)]:
    persist(pd.DataFrame(v),f)
 print('Shared feature set:',len(common))
 print(pd.DataFrame(total).query('support=="native"')[['study','view','brier','historyBrier','empirical','ensemble','rankLoss','empiricalRank']].round(5).to_string(index=False))
def aggregate():
 p=table('primary');q=table('participation')
 A=table('archive_estimates').query('stage=="finite"')
 f=table('forecast_summary').query('rule=="CalQL"')
 st=p[['study','rows','success','first','mean','allocation','gainAvg','gainRaw','k2gain']].copy()
 st['varianceShare']=st.allocation/st['mean']
 st=st.merge(q[['study','pairs','minimumQ','firstDistinct','mainDistinct','lockedWithSensitivity']],on='study',validate='one_to_one',sort=False)
 for label in ['redraw','influ']:
    s=table(label+'_summary')
    x=s.drop(columns='study').add_prefix(label+'_');x['study']=s.study
    st=st.merge(x,on='study',validate='one_to_one',sort=False)
 st.loc[st.rows==0,'influ_sign_reversals']=np.nan
 for m,pre in [('sign_split','split'),('sign_averaged','average'),('raw','raw')]:
    a=A[A.method==m].set_index('study')
    for k in ['mseGap','mseGap_jk','disagreementGap','disagreementGap_jk','excessGap','excessGap_jk']:
        st[pre+k]=st.study.map(a[k])
 assert len(st)==5 and len(f)==sum(p.rows>0)
 assert list(st.study)==list(p.study)
 persist(st,'study_summary')
 t=table('thresholds')
 agg=[]
 for (a,b),v in t.groupby(['alpha','beta']):
    assert len(v)==5
    agg.append(dict(discovery=a,validation=b,eligible=(v.eligible>0).sum(),positive=(v['mean']>TOL).sum(),negative=(v['mean']< -TOL).sum(),empty=(v.eligible==0).sum()))
 persist(pd.DataFrame(agg),'threshold_summary')
 d=table('transfer_summary');skin=d.query('section=="transport"');follow=d.query('section=="ad"')
 assert len(skin)==2 and len(follow)==3
 from lineage import study_totals
 totals,x=study_totals()
 persist(totals,'population_totals')
 verdict=[]
 def push(n,v,valid,success,criterion,independent=None):
    if independent is None:independent=v.study.map(x)
    assert len(v)==len(valid)==len(success)==len(independent)
    assert valid.index.equals(independent.index) and independent.notna().all()
    passed=valid&success
    verdict.append(dict(question=n,total=len(v),evaluable=int(valid.sum()),favorable=int(passed.sum()),
                    numericalPass=bool(passed.all()),eligibleExternal=int(independent.sum()),
                    externalFavorable=int((independent&passed).sum()),met=bool((independent&passed).all()),test=criterion))
 push('large_archive',p,p.eligible==8,p['mean']>TOL,'all 5 nonempty with positive split minus direct loss')
 push('transport',skin,skin.coverage>=.5,skin.gainBrier>TOL,'both first assignments favor gene forecasts over own means')
 push('followup_atopic',follow,follow.coverage>=.5,follow.bias>TOL,'all 3 first assignments overpredict the replication fraction')
 z=follow.assign(family=np.where(follow.study==65832,2,1),independent=follow.study.map(x)).groupby('family')[['coverage','bias','independent']].min()
 push('followup_by_depositor',z,z.coverage>=.5,z.bias>TOL,'all studies in both depositor groups overpredict',z.independent)
 persist(pd.DataFrame(verdict),'decisions')
 print(pd.DataFrame(verdict).drop(columns='test').to_string(index=False))
def main():
 import swaps,sys,pilot_check,coverage_rates
 extend();skin_diagnostics.report();boundary.report();aggregate();exact_examples.main()
 pilot_check.report();coverage_rates.report()
 import yield_diagnostic
 yield_diagnostic.calculate()
 if '--pre-precision' not in sys.argv:
    import precision
    precision.evaluate()
 if '--pre-swap' not in sys.argv:
    swaps.report()
    if '--pre-pool' not in sys.argv:
        import panel_results
        panel_results.report()
if __name__=='__main__':
 import sys
 if '--skin' in sys.argv:extend()
 else:main()
