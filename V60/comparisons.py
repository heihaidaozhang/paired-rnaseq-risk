"""Historical benchmark. Never classify a prior application as new."""
from pathlib import Path as P
import pandas as pd,numpy as np,sys
comp=['MainCal','Main','QLPlus']
models=['VoomPlus',*comp]
def gather(root):
    v=P(root)
    x=pd.read_csv(v/'V58/expected/results/scores.csv')
    y=pd.read_csv(v/'V59/expected/scores.csv')
    z=pd.read_csv(v/'V59/expected/residual_scores.csv')
    cols=['study','assignment','endpoint','model','observed','forecast','brier','mae']
    def full(a):
        return a[(a.role=='full')&(a.assignment<=12)&a.model.isin(models)][cols]
    x,y=full(x[x.endpoint=="QL"]),full(y)
    z['study']=132195
    z=full(z[z.source=='local'])
    a=x[x.study.isin([197056,268958])].query('endpoint=="QL"')
    b=y[y.study.isin([197056,268958])].query('endpoint=="QL"')
    key=cols[:4]
    assert len(a)==96 and np.allclose(a.set_index(key).sort_index(),b.set_index(key).sort_index(),atol=1e-10,rtol=0)
    data=pd.concat([x[~x.study.isin(y.study)],y,z],ignore_index=True)
    assert not data.duplicated(key).any()
    assert len(data.query('endpoint=="QL"'))==16*12*4
    return data
def calc(data,out):
    out=P(out);out.mkdir(exist_ok=True,parents=True)
    def emit(a,k):
        t=pd.DataFrame(a)
        assert t.notna().all().all(),k
        t.to_csv(out/(k+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
    gains=[];rows=[]
    for (e,ep),d in data.groupby(['study','endpoint']):
        def vals(m):
            x=d[d.model==m].set_index('assignment').sort_index()
            assert list(x.index)==list(range(1,13))
            return x[['brier','mae']].values
        v=vals('VoomPlus')
        passed=np.ones(12,dtype=bool);joint=True
        for c in comp:
            u=vals(c)
            g=u-v;b,r=g.mean(0)
            both=(g>1e-10).all(1);passed&=both
            joint&=min(b,r)>1e-10
            gains.append(dict(study=e,endpoint=ep,comparator=c,brier=b,rate=r,
                             wins_B=sum(g[:,0]>1e-10),wins_A=sum(g[:,1]>1e-10),joint=sum(both),
                             first=int(both[0]),positive_both=int(min(b,r)>1e-10)))
        rows.append(dict(study=e,endpoint=ep,voom_brier=v[:,0].mean(),voom_rate=v[:,1].mean(),
                         beats_three=int(joint),all_wins=passed.sum(),first=int(passed[0]),nine_and_first=int(joint and passed[0] and passed.sum()>=9)))
    emit(gains,'contrasts');emit(rows,'joint')
    emit(data.groupby(['study','endpoint','model'],as_index=False)[['observed','forecast','brier','mae']].mean(),'means')
    a=pd.DataFrame(gains).query('endpoint=="QL"').copy()
    a['cluster']=a.study.replace({145092:145091,249027:213761})
    skin=[197056,268958,145091,132195]
    older=sorted(set(a.cluster)-set(skin+[287022]))
    ans=[]
    for c,w in a.groupby('comparator'):
        t=w.groupby('cluster')[['brier','rate']].mean()
        for category,ids in [('Skin',skin),('Other',older),('Skin_without_treated_study',skin[:-1]),('All',list(t.index))]:
            f=t.loc[ids]
            for omit in [0,*ids]:
                q=f.drop(omit) if omit else f
                b,r=q.mean()
                ans.append(dict(group=category,comparator=c,omit=omit,n=len(q),brier=b,rate=r,
                                positive_B=sum(q.brier>1e-10),positive_A=sum(q.rate>1e-10),
                                joint=sum((q>1e-10).all(1))))
    emit(ans,'cluster')
if __name__=='__main__':calc(gather(sys.argv[1]),sys.argv[2])


