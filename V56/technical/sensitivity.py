"""Retrospective sensitivity study. Read a completed V55 replay and local R intermediates."""
from pathlib import Path
import os
for name in ["OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"]:
    os.environ[name]="1"
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from collections import Counter
import sys,os
base=Path(sys.argv[1]).resolve()
os.chdir(Path(__file__).resolve().parent)
dest=Path('tables')
dest.mkdir(exist_ok=True)
E=['330551','193309','151243','155176','311770']
F=np.load(base/'base52/payload/frozen_source.npz')
sym=F['symbol']
programs={'pigment':'TYRP1 PMEL DCT TYR MLANA','epidermal':'IL36G DEFB4A S100A7 S100A8 S100A9 PI3'}
def save(rows,name):
    df=pd.DataFrame(rows)
    df.to_csv(dest/(name+'.csv'),index=False,float_format='%.12g',lineterminator='\n')
    return df
def load(e,j,extra=False):
    return np.fromfile(Path('private')/(('x' if extra else '')+e+'_'+str(j)+'.bin'),dtype='<f8').reshape(3,-1)
def index(e):
    labels=np.load(base/'geo54/inputs'/f'{e}.npy')
    n=Counter(labels)
    return {g:i for i,g in enumerate(labels) if g and n[g]==1}
def adjust(p):
    # Missing values denote genes outside a draw's native CPM filter.
    q=np.ones(len(p))
    ii=np.where(np.isfinite(p))[0]
    ix=ii[p[ii].argsort()]
    q[ix]=np.minimum.accumulate((p[ix]*len(ix)/np.arange(1,len(ix)+1))[::-1])[::-1].clip(0,1)
    return q
idx={e:index(e) for e in E}
shared=set.intersection(*(set(idx[e]) for e in E))
alltested=set(shared)
for e in E:
    keep=np.logical_and.reduce([np.isfinite(load(e,j)[0]) for j in range(1,25)])
    alltested.intersection_update({g for g,i in idx[e].items() if keep[i]})
universe=sorted(alltested)
common_source=sorted(set(sym[F['unique']]) & shared)
core=sorted(set(common_source)&alltested)
assert len(universe)>len(core)>0
def labels(q,lf,si,ti,level=.05,effect=0):
    beta=np.where(np.isfinite(lf[ti]),lf[ti],0.0)
    return ((q[ti]<=level)&(beta*F['sg'][si]>0)&(np.abs(beta)>=effect))
def score(est,y):
    k=y.sum()
    d=est.mean(1)-y.mean()
    auc=(rankdata(est,axis=1).mean(0)@y-k*(k+1)/2)/(k*(len(y)-k)) if 0<k<len(y) else np.nan
    return dict(forecast=est.mean(),brier=((est-y)**2).mean(),mae=np.abs(d).mean(),auc=auc)
scores=[]; contrast=[]; overview=[]; bio=[]; extras=[]
for e in E:
    m=idx[e]
    z=np.load(base/'work'/f'events{e}.npz')
    si=z['si']
    ti=np.array([m[g] for g in sym[si]])
    us=np.array([m[g] for g in universe])
    allpanel=np.arange(len(si))
    sharedpanel=np.flatnonzero(np.isin(sym[si],common_source))
    cp=np.flatnonzero(np.isin(sym[si],core))
    assert len(cp)==len(core) and len(sharedpanel)==len(common_source)
    methods={}
    for tag,keys in [('',('Gene','Main')),('A',('Projected',)),('B',('Stack',))]:
        with np.load(base/'work'/f'forecasts{tag}{e}.npz') as f:
            for key in keys: methods[key]=f[key]
    ref=pd.read_csv(base/f'expected/scoresA{e}.csv').query("method=='Projected'").sort_values('draw')
    n,d=map(int,(base/f'ext/{e}.cfg').read_text().split()[2:4])
    counts=np.fromfile(base/f'ext/{e}.bin',dtype='<i4').reshape(2*n,d)
    depth=counts.sum(1)
    jobs=(base/f'ext/validation{e}.txt').read_text().splitlines()
    for j in range(1,25):
        p,lf,abundance=load(e,j)
        q=adjust(p)
        q2=np.ones_like(q)
        q2[us]=adjust(p[us])
        assert np.all(np.isfinite(p[us]))
        native=labels(q,lf,si,ti)
        assert np.array_equal(native,z['y'][j-1])
        overview.append(dict(study=e,draw=j,shared_unique_symbols=len(shared),native_tests=np.isfinite(p).sum(),native_panel=len(si),shared_panel=len(sharedpanel),common_tests=len(us),common_scored=len(cp)))
        orient=lf[ti[cp]]*F['sg'][si[cp]]
        sig=q2[ti[cp]]<=.05
        contrast.append(dict(study=e,draw=j,directional_fraction=(orient>0).mean(),negative_significant=((orient<0)&sig).mean(),same_significant=((orient>0)&sig).mean(),any_significant=sig.mean(),median_signed_logFC=np.median(orient),median_absolute_logFC=np.median(abs(orient)),median_logCPM=np.median(abundance[ti[cp]]),overall_significant=(q2[us]<=.05).mean()))
        for scenario,w,adj,level,effect in [
            ('native',allpanel,q,.05,0),
            ('mapped',sharedpanel,q,.05,0),
            ('tested',cp,q,.05,0),
            ('common',cp,q2,.05,0),
            ('common01',cp,q2,.01,0),
            ('common10',cp,q2,.10,0),
            ('commonFC',cp,q2,.05,np.log2(1.5))]:
            y=labels(adj,lf,si[w],ti[w],level,effect).astype(float)
            for name,vals in methods.items():
                out=score(vals[j-1][:,w],y)
                if name=='Projected' and scenario=='native':
                    for k,v in out.items():
                        assert np.isclose(v,ref.iloc[j-1][k],atol=1e-10,rtol=0,equal_nan=True)
                scores.append(dict(study=e,draw=j,scenario=scenario,method=name,denominator=len(w),hits=int(y.sum()),rate=y.mean(),**out))
        # Fixed historical draw membership, using pre-mask library sizes for biological descriptions.
        loc=np.array(jobs[j-1].split()[1:],int)-1
        ix=np.r_[loc,n+loc]
        for program,words in programs.items():
            names=words.split()
            assert set(names)<=shared
            a=np.array([m[g] for g in names])
            v=np.log2(counts[ix][:,a]*1e6/depth[ix,None]+.5)
            per_patient=(v[:12]-v[12:]).mean(1)
            in_panel=np.isin(sym[si],names)
            bio.append(dict(study=e,draw=j,program=program,genes=len(a),source_genes=in_panel.sum(),replicated=native[in_panel].sum(),paired_mean=per_patient.mean(),paired_median=np.median(per_patient),positive=(per_patient>0).mean(),negative=(per_patient<0).mean(),mean_control_logcpm=v[12:].mean(),mean_lesion_logcpm=v[:12].mean()))
    if '--native-only' in sys.argv:continue
    nstrict=24 if e in ('330551','193309') else 0
    for j in range(1,nstrict+4):
        p,lf,_=load(e,j,extra=True)
        q=adjust(p)
        new=labels(q,lf,si,ti)
        old=z['y'][j-1 if j<=nstrict else 0]
        extras.append(dict(study=e,scenario='strict' if j<=nstrict else 'thin',rep=j if j<=nstrict else j-nstrict,tests=np.isfinite(p).sum(),denominator=len(si),hits=new.sum(),rate=new.mean(),reference=old.mean(),delta=new.mean()-old.mean()))
def summary(frame,by,filename):
    rows=[]
    for k in [1,24]:
        means=frame.loc[frame.draw<=k].drop(columns=['draw']).groupby(by,as_index=False,sort=False).mean(numeric_only=True)
        means.insert(1,'draws',k)
        rows.append(means)
    save(pd.concat(rows,ignore_index=True),filename)
save(overview,'counts')
summary(save(scores,'scores'),['study','scenario','method'],'overview')
summary(save(contrast,'direction'),['study'],'orientation')
summary(save(bio,'programs'),['study','program'],'program_means')
if extras:
    x=save(extras,'extras')
    save(x.groupby(['study','scenario'],sort=False,as_index=False).agg(repeats=('rate','size'),mean=('rate','mean'),ref=('reference','mean'),min=('rate','min'),max=('rate','max'),diff=('delta','mean')),'extra_means')
print(len(shared),len(common_source),len(universe),len(core),'PASS')
