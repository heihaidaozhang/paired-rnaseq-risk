"""Exploratory composition diagnostic within one previously evaluated study."""
from extension import e,write,read,P,np,pd,fit,check,fits,persist,score_predictions,seal,stamp,sys
def paths(public=False):
 if not public:assert not P('plan/CaseMix.sha256').exists() and not list(P('fit').glob('mix306437*'))
 b=read(e)
 b=b[b['week 1_(v1)_or_week_12_(v12)']=='V1'].copy()
 b['key']=b.title.str.extract(r'^(\d+)V1(?:L|PL)\d?$')
 u=pd.crosstab(b.key,b['lesional (ls)_or_nonlesional_(nl)'])
 keys=sorted(u[(u.LS==1)&(u.NL==1)].index)
 a=b[b['lesional (ls)_or_nonlesional_(nl)']=='LS'].set_index('key').loc[keys].reset_index()
 assert len(a)==33
 order=['GTG360','GTG508','GTG559'];sizes=[4,6,2]
 rng=np.random.default_rng([52,306437,1])
 choices={}
 def key(v):
    k=tuple(sorted(v))
    if k not in choices:choices[k]=len(choices)
    return choices[k]
 design=[]
 for j in range(24):
    seq=[]
    for disease in ['Atopic dermatitis','Psoriasis']:
        q=np.concatenate([rng.permutation(np.flatnonzero((a.batch==label)&(a.disease==disease)))[:n] for label,n in zip(order,sizes)])
        assert len(q)==12
        seq.append(q)
    perm=rng.permutation(12)
    for k in range(13):
        r=seq[0].copy();r[perm[:k]]=seq[1][perm[:k]]
        assert a.iloc[r].batch.value_counts().loc[order].tolist()==sizes
        assert len(set(r))==12 and a.iloc[r].disease.eq('Psoriasis').sum()==k
        design.append(dict(draw=j+1,psoriasis=k,code=key(r)))
 ix=np.flatnonzero(a.disease=='Atopic dermatitis');assert len(ix)==13
 for j in range(13):design.append(dict(draw=j+1,psoriasis=-1,code=key(np.delete(ix,j))))
 write('mix',e,[(str(h)+'Y',np.array(k)) for k,h in choices.items()])
 persist(pd.DataFrame(design),'mix_layout')
 print(len(design),'positions',len(choices),'distinct sets')
 if not public:
    P('plan/CaseMix.utc').write_text(stamp())
    seal([P(v) for v in ['plan/CaseMix.md','plan/CaseMix.utc','plan/Extension.sha256','scripts/casemix.py','ext/mix306437.txt','results/mix_layout.csv']],'plan/CaseMix.sha256')
def extract():
 h=np.load('source/frozen_predictions.npz')
 m=np.load('work/map306437.npz')
 si,ti=m['si'],m['ti']
 y={}
 for v in pd.read_csv('results/mix_layout.csv').code.unique():
    t=fit(e,'mix',str(v)+'Y')
    y['y'+str(v)]=((t[0,ti]<=.05)&(h['sg'][si]*t[1,ti]>0)).astype('uint8')
 np.savez_compressed('replay/casemix.npz',si=si,**y)
def score(ref='results'):
 F=np.load('replay/casemix.npz')
 source=pd.read_csv('replay/origin.tsv.gz',sep='\t',float_precision='round_trip').to_numpy().T[:,F['si']]
 x,sy=source[:14],source[14:];m=sy.mean(1);past=(m.sum()-m)/13
 layout=pd.read_csv(P(ref)/'mix_layout.csv')
 acc=[]
 for c in layout.code.unique():
    a=score_predictions(x,F['y'+str(c)][None].astype(float),False,past)
    acc.append(dict(code=c,obsMinusMean=-a['bias'],gainHist=a['historyBrier']-a['brier'],**a))
 res=layout.merge(pd.DataFrame(acc),on='code',how='left',validate='many_to_one')
 persist(res,'mix_draws')
 out=res.groupby('psoriasis').agg(n=('draw','size'),distinct=('code','nunique'),meanP=('meanP','mean'),meanY=('meanY','mean'),first=('obsMinusMean','first'),minimum=('obsMinusMean','min'),maximum=('obsMinusMean','max'),mean=('obsMinusMean','mean'),above=('obsMinusMean',lambda u:sum(u>0)),gain=('gainBrier','mean'),gainHist=('gainHist','mean'),rankLoss=('rankLoss','mean')).reset_index()
 persist(out,'mix_summary')
 a=res.query('psoriasis>=0').pivot(index='draw',columns='psoriasis',values='obsMinusMean')
 d=np.diff(a.to_numpy(),axis=1)
 persist(pd.DataFrame(dict(draw=a.index,endpoint_difference=a[12]-a[0],positive_steps=(d>0).sum(1),upcrossings=((a.to_numpy()[:,1:]>0)&(a.to_numpy()[:,:-1]<=0)).sum(1))),'mix_paths')
 print(out[['psoriasis','distinct','minimum','mean','maximum','above']].to_string(index=False))
if __name__=='__main__':
 if sys.argv[1]=='lock':paths()
 if sys.argv[1]=='run':
    check('plan/CaseMix.sha256');check('plan/Extension.sha256')
    print(stamp(),'exploration begins')
    fits('mix',e,int(sys.argv[2]),'q')
    extract();score();check('plan/CaseMix.sha256')
