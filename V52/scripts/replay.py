"""Offline replay from non-person-level block summaries and feature scores.
Run in an extracted archive. The original reference tables stay under expected/.
"""
from pathlib import Path as P
import sys,os,shutil
root=P.cwd()
if not (root/'expected').is_dir():
 raise SystemExit('Use a separate copy containing expected/ and replay/ (see README).')
from score import *
from forecast_table import safe_tables
from transfer import old_allocations,cross_risk
import secondary,atopic,casemix,finite
def replay_row(e,stage):
 t=pd.read_csv(f'replay/{stage}{e}.csv',float_precision='round_trip')
 rec=[]
 for row in t.to_dict('records'):
    v={k:row[k] for k in ['study','stage','draw','alpha','beta','rows']}
    if v['rows']:
        p,y=[np.array([row[c+str(i)] for i in range(8)]) for c in 'py']
        assert np.isfinite(p).all() and np.isfinite(y).all()
        v.update(meanP=p.mean(),meanY=y.mean(),**{c+str(i):row[c+str(i)] for c in 'py' for i in range(8)},**reference_loss(p,y))
    rec.append(v)
 z=pd.DataFrame(rec)
 persist(z,stage+e)
 if stage!='main':return
 r=np.load(f'replay/forecasts{e}.npz')
 p,y=r['p'],r['y'].astype(float)
 a=t.query('alpha==.05 and beta==.05')
 assert len(a)==8 and p.shape==(8,2,8,int(a.iloc[0].rows))
 rr=[]
 if y.shape[-1]:
    for j in range(8):
        target=y[j];w=a.iloc[j]
        np.testing.assert_allclose(p[j,0].mean(1),[w['p'+str(k)] for k in range(8)],atol=1e-13,rtol=0)
        np.testing.assert_allclose(target.mean(1),[w['y'+str(k)] for k in range(8)],atol=1e-13,rtol=0)
        for rule,forecast in zip(['CalQL','voom'],p[j]):
            rr.append(dict(study=e,draw=j+1,rows=y.shape[-1],rule=rule,**score_predictions(forecast,target,True)))
 header=['study','draw','rows','rule','brier','constant','gainBrier','halfBrier','rankLoss','rateMAE','meanP','meanY','bias','comparisons','validRank']
 persist(pd.DataFrame(rr,columns=header),'forecasts'+e)
def transfer_outputs(mixed):
 allrows=[];panels=[];risk=[]
 for e,name in (secondary.groups[2:] if mixed else secondary.groups[:2]):
    f,s,ix,Y=secondary.read(e)
    x=f[:,ix];m=s[:,ix].mean(1);q=x.mean(1);past=(m.sum()-m)/13
    ab=old_allocations(q,m)
    for j,y in enumerate(Y):
        base=dict(study=e[:6],draw=j+1,mapped=len(ix),total=f.shape[1],coverage=len(ix)/f.shape[1])
        if mixed:base['view']=name
        def single(y):
            a=dict(**base,**score_predictions(x,y,False,past))
            if not mixed:
                b=secondary.bounds(f,s,ix,y)
                a.update(fullBest=b['lossLo'],fullWorst=b['lossHi'])
            return a
        allrows.append(single(y))
        for k,row in enumerate(y):panels.append(dict(panel=k+1,**single(row[None])))
        if len(y)==2:
            a=dict(study=e[:6],draw=j+1,**cross_risk(ab,q,y.mean(1)))
            if mixed:a.update(view=name)
            risk.append(a)
 prefix='mixed_' if mixed else 'transport_'
 z=pd.DataFrame(allrows)
 persist(z,prefix+'draws');persist(pd.DataFrame(panels),prefix+'panels');persist(pd.DataFrame(risk),prefix+'risk')
 if not mixed:
    a=z[z.draw==1].copy();a['success']=(a.coverage>=.5)&(a.gainBrier>1e-14)
    persist(a,prefix+'primary')
    g=z.groupby('study',sort=False).agg(n=('draw','size'),gainMean=('gainBrier','mean'),gainMin=('gainBrier','min'),gainMax=('gainBrier','max'),wins=('gainBrier',lambda x:(x>1e-14).sum()),averageRateMAE=('rateMAE','mean'),averageRank=('rankLoss','mean')).reset_index()
    persist(g,prefix+'sensitivity')
def check_tables(partial=False):
 checks=[];maximum=0
 for f in sorted(P('expected').glob('*.csv')):
    out=P('results')/f.name
    if partial and not out.exists():continue
    if f.name in ancillary:continue
    assert out.exists(),f.name
    a,b=(pd.read_csv(t,float_precision='round_trip') for t in [f,out])
    assert a.shape==b.shape and set(a)==set(b),f.name
    worst=0
    for k in a:
        if a[k].dtype.kind in 'fiu' and b[k].dtype.kind in 'fiu':
            m,n=a[k].to_numpy(float),b[k].to_numpy(float)
            assert np.array_equal(np.isnan(m),np.isnan(n)),(f,k)
            if np.isfinite(m).any():worst=max(worst,np.nanmax(abs(m-n)))
            assert worst<5e-12,(f,k,worst)
        else:
            assert a[k].fillna('').astype(str).equals(b[k].fillna('').astype(str)),(f,k)
    maximum=max(maximum,worst)
    checks.append(dict(table=f.name,rows=len(a),columns=len(a.columns),max_numeric_error=worst))
 assert checks
 pd.DataFrame(checks).to_csv('checks/offline.csv',index=False)
 print('PASS',len(checks),'regenerated numeric tables, maximum absolute discrepancy',maximum)
ancillary={'cohorts.csv','input_qc.csv','mixed_qc.csv','ad_qc.csv','historical_files.csv','lock_index.csv','participation.csv','development_provenance.csv','mix_layout.csv'}
def run(partial=False):
 for p in ['checks','results']:P(p).mkdir(exist_ok=True)
 for k in ancillary:
    if (P('expected')/k).is_file():shutil.copyfile(P('expected')/k,P('results')/k)
 for stage in ('main','redraw','influ','finite','precise'):
    if partial and stage!='main':continue
    if stage=='precise' and '--pre-precision' in sys.argv:continue
    for e in (finite.eligible if stage in ('finite','precise') else cohorts):replay_row(e,stage)
    if stage=='finite':finite.evaluate()
    elif stage!='precise':safe_tables(stage)
 transfer_outputs(False);transfer_outputs(True)
 secondary.main()
 casemix.score()
 if not partial:atopic.score()
 if not partial:
    import synthesis
    synthesis.main()
 check_tables(partial)
if __name__=='__main__':run('--partial' in sys.argv)
