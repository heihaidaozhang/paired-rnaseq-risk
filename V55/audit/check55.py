"""Independent post-fit audit of 18 locked V55 forecasts, without importing study code.
Usage after all studies are fitted and scored: python audit/check55.py [V55_ROOT [V54_ROOT]]
Original output timestamps required for chronology checks. No source or target data are modified.
"""
from pathlib import Path
import datetime as dt
import csv,hashlib,re,sys,collections,itertools,os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np,pandas as pd
from scipy.special import expit
out=Path(__file__).resolve().parent
from scipy.optimize import brentq
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else out.parent
prior=Path(sys.argv[2]).resolve() if len(sys.argv)>2 else None
b=root/'base52'
def sha(x):return hashlib.sha256(x).hexdigest()
def close(a,b,tol=1e-10):
    assert np.allclose(a,b,atol=tol,rtol=0,equal_nan=True),np.nanmax(abs(np.array(a)-np.array(b)))
def read(path):return (root/path).read_text(encoding='utf8')
def utc(x):return dt.datetime.fromtimestamp(x,dt.timezone.utc).isoformat()
def frame(path):return pd.read_csv(root/path,float_precision='round_trip')
cohorts=frame('plan/cohorts.csv').set_index('study')
files=list(map(str,cohorts.index))
assert set(files)=={'330551','193309','151243','155176','311770'}
assert set(cohorts.condition)=={'hidradenitis suppurativa','vitiligo','atopic dermatitis'}
assert all((root/f'fit/validation{e}_d{j}Y_q.ok').exists() for e in files for j in range(24)), 'All fits required'
assert all((root/f'results/scores{flag}{e}.csv').exists() for e in files for flag in ['','A','B']), 'All scores required'
def verifylock(e):
    ts,*rows=read(f'locks/{e}.txt').splitlines()
    stamp=dt.datetime.fromisoformat(ts).timestamp()
    paths=set()
    for line in rows:
        h,k=line.split('  ',1)
        if k.replace('\\','/').endswith('/base52/refit51.R'):k='base52/refit51.R'
        p=Path(k)
        assert not p.is_absolute() and '..' not in p.parts
        assert sha((root/p).read_bytes())==h,(e,p.name)
        paths.add(k)
    assert len(paths)==len(rows)
    return stamp,paths
t0,manifest=verifylock('all')
needed={'base52/refit51.R','base52/payload/frozen_source.npz','results/parameters.csv','plan/gram.csv',
        'plan/weights.csv','plan/cohorts.csv','plan/Eligibility.md','plan/Protocol55.md',
        'code/model.py','code/v55.py','code/target.py','code/study.py','code/project.py','code/stack.py'}
assert needed <= manifest, needed-manifest
def timing_check(e):
    ta,a=verifylock(e)
    tb,bfiles=verifylock('secondary'+e)
    assert ta<=tb<=t0
    assert {f'ext/{e}.bin',f'ext/{e}.cfg',f'ext/validation{e}.txt',f'exclude{e}.txt',f'geo54/inputs/{e}.npy'}<=a
    assert {f'results/{x}{e}.csv' for x in ['digest','secondaryHash','extraHash','predicted','splits']}<=manifest
    assert f'results/secondaryHash{e}.csv' in bfiles
    for suf in ['bin','cfg']:
        assert (root/f'ext/{e}.{suf}').read_bytes()==(root/f'geo54/inputs/{e}.{suf}').read_bytes()
    times=[(root/f'work/forecasts{tag}{e}.npz').stat().st_mtime for tag in ['','A','B']]
    assert all(t<=limit+.01 for t,limit in zip(times,[ta,tb,t0]))
    binaries=[root/f'fit/validation{e}_d{j}Y_q.bin' for j in range(24)]
    earliest=min(p.stat().st_mtime for p in binaries)
    latest=max(p.with_suffix('.ok').stat().st_mtime for p in binaries)
    assert earliest>=t0
    return dict(study=e,manifest_files=len(a),secondary_files=len(bfiles),all_files=len(manifest),
        prediction_utc=utc(max(times)),lock_utc=utc(t0),earliest_QL_write_utc=utc(earliest),
        latest_QL_ok_utc=utc(latest),lag_seconds=round(earliest-t0,4))

original=pd.read_csv(b/'payload/source_list.tsv',sep='\t')
f=np.load(b/'payload/frozen_source.npz')
origin=pd.read_csv(b/'replay/origin.tsv.gz',sep='\t',float_precision='round_trip')
pr=origin.filter(regex='^p').values.T
hist=origin.filter(regex='^s').values.T
close(pr,f['p']);close(hist,f['y']);close(original.sign.values,f['sg'])
history=np.stack([(.5+np.delete(hist,j,axis=0).sum(0))/14 for j in range(14)])
markers='IL17A IL17F IL19 IL36G DEFB4A CXCL1 CXCL2 CXCL8 CCL20 LCN2 PI3 S100A7 S100A8 S100A9'.split()
reserved=set('RPLP0 RPL13A RPS18 PPIA TBP HPRT1 GUSB YWHAZ PTPRC CD3D CD3E CD79A LST1 TYROBP PECAM1 VWF EMCN KDR RAMP2 CDH5 COL1A1 COL1A2 COL3A1 DCN LUM FAP EPCAM KRT8 KRT18 KRT19 KRT7 MUC1 MKI67 TOP2A BIRC5 UBE2C CDC20 CCNB1 CA9 SLC2A1 LDHA VEGFA BNIP3 PDK1 HBA1 HBA2 HBB ALAS2 GYPA AHSP ISG15 IFIT1 IFIT3 MX1 OAS1 STAT1'.split()+read('base52/random43.txt').split())
assert len(reserved)==104
parameters=frame('results/parameters.csv')
par={k:v.dropna().astype(float).to_numpy() for k,v in parameters[parameters.omitted=='All'].set_index('term').drop(columns='omitted').iterrows()}
th={j:par.pop('breaks'+str(j)) for j in (1,2)}

names='Frozen History Source Diagnosis Marker Coherence Bit1 Bit2 Gene Main Fusion Ensemble'.split()
w=frame('plan/weights.csv')
assert list(w.method)==names
weights=dict(zip(names,w.weight))
def audit_stack():
    g=frame('plan/gram.csv')
    assert list(g.columns)==names
    gram=g.values.reshape(5,12,12)
    assert np.linalg.eigvalsh(gram).min()>-1e-10
    close(gram,gram.transpose(0,2,1))
    maxerr=None
    if prior:
        for fpath in ['results/parameters.csv','base52/refit51.R','base52/payload/frozen_source.npz',
                      'code/model.py','code/target.py','code/study.py','code/project.py']:
            assert sha((root/fpath).read_bytes())==sha((prior/fpath).read_bytes()), fpath
        maxerr=0.
        for i,e in enumerate(['244679','283313','306437','137430','141571']):
            key='306437M' if e=='306437' else e
            sample=pd.read_csv(b/f'replay/target{key}.tsv.gz',sep='\t')
            y=sample.iloc[:,1::((sample.shape[1]-1)//24)].to_numpy(float).T
            with np.load(prior/f'work/forecasts{e}.npz') as z:
                # Sum panel-specific inner products before averaging.
                q={name:z[name] for name in names}
                check=np.zeros((12,12))
                for j in range(24):
                    err=np.stack([q[t][j]-y[j] for t in names])
                    check+=np.einsum('ipg,jpg->ij',err,err,optimize=True)/err[0].size/24
                close(gram[i],check)
                maxerr=max(maxerr,np.max(abs(gram[i]-check)))
            del q
    A=gram.mean(axis=0)+1.e-5*np.eye(12)
    x=w.weight.values
    assert np.all(x>=0) and abs(x.sum()-1)<1.e-12
    # Solve equality constrained ridge problem on the active face and
    # verify all omitted directions by the convex optimality condition.
    active=x>0
    sol=np.zeros(12)
    sol[active]=np.linalg.solve(A[active,:][:,active],np.ones(sum(active)))
    sol/=sol.sum()
    assert min(sol)>=0 and np.min(A@sol)-sol@A@sol>=-1e-12
    assert np.max(abs(sol-x))<1.e-5
    outrow=dict(original_gram_error=maxerr,weight_error=np.max(abs(x-sol)),
                kkt_gap=x@A@x-min(A@x),objective_gap=x@A@x-sol@A@sol)
    print('Stack',outrow,flush=True)
    pd.DataFrame([outrow]).to_csv(out/'stack_check.csv',index=False)
def project_independently(p,rate,odds=False):
    v=np.empty_like(p)
    for j,(x,t) in enumerate(zip(p,rate)):
        if odds:
            a=np.clip(x,1e-15,1-1e-15)
            s=np.log(a)-np.log1p(-a)
            transform=lambda u:expit(s+u)
            lo,hi=-100.,100.
        else:
            transform=lambda u:np.minimum(1.,np.maximum(0.,x+u))
            lo,hi=-1.,1.
        u=brentq(lambda z:transform(z).mean()-t,lo,hi,xtol=1e-14)
        v[j]=transform(u)
    close(v.mean(axis=1),rate,1.e-12)
    return v
def scores(p,y):
    # Pairwise interpretation of AUROC, including half ties.
    auc=[]
    for v in p:
        positive=v[y];negative=np.sort(v[~y])
        if len(positive)*len(negative)>0:
            hits=sum(np.searchsorted(negative,positive,side=side).sum() for side in ('left','right'))
            auc.append(.5*hits/(len(positive)*len(negative)))
        else:auc.append(float('nan'))
    d=p.mean(1)-y.mean()
    return np.array([y.mean(),p.mean(),np.mean((p-y)**2),np.mean(abs(d)),d.mean(),np.mean(auc)])
def predictions(p,h,d,diag,idx,ll,sg):
    aligned=d[:,idx]*sg
    avg=aligned.sum(axis=0)/6
    var=((aligned-avg)**2).sum(axis=0)/5
    z=np.clip(avg/np.sqrt((var+.25)/6),-6,6)
    coherence=sum(z>1)/len(z)
    marker=d[:,ll].mean()/3
    gene=z/2
    l=np.clip(np.log(p)-np.log1p(-p),-6,6)/2
    seed=[1,l,(np.log(h)-np.log1p(-h))/2]
    features={'Diagnosis':diag,'Marker':marker,'Gene':gene,'Coherence':coherence*4-2}
    cols={'Source':seed}
    for k,v in features.items():cols[k]=seed+[v]
    cols['Main']=seed+list(features.values())
    cols['Fusion']=cols['Main']+[features['Coherence']*gene,features['Coherence']*l]
    for j in (1,2):
        bucket=int(np.digitize(coherence,th[j]))
        cols['Bit'+str(j)]=seed+[int(bucket==k) for k in range(1,2**j)]
    m={'Frozen':p,'History':h}
    for name,v in cols.items():
        assert len(v)==len(par[name])
        m[name]=expit(sum(c*x for c,x in zip(par[name],v)))
    m['Ensemble']=np.mean([m[k] for k in features],axis=0)
    # The counterfactual changes just the diagnosis entry in the Main
    # design. The five-component rate consensus remains fixed.
    rate=np.sort([m[k].mean(1) for k in ['Source','Marker','Gene','Coherence','Bit2']],axis=0)[2]
    other=cols['Main'].copy()
    other[3]=1
    alt=expit(sum(x*c for x,c in zip(other,par['Main'])))
    m['Stack']=sum(m[k]*weights[k] for k in names)
    m['Flat']=np.tile(rate[:,None],(1,p.shape[1]))
    m['GeneProjection']=project_independently(m['Gene'],rate)
    m['Projected']=project_independently(m['Main'],rate)
    m['OddsProjected']=project_independently(m['Main'],rate,True)
    m['CodeSensitivity']=project_independently(alt,rate)
    return m
def audit(e):
    timing=timing_check(e)
    dim=read(f'ext/{e}.cfg').split()
    n,g=map(int,dim[2:4])
    mat=np.fromfile(root/f'ext/{e}.bin',dtype='<i4').reshape(2,n,g)
    assert mat.min()>=0 and mat.sum(2).min()>0
    assert len({sha(r.tobytes()) for v in mat for r in v})==2*n
    gene_names=np.load(root/f'geo54/inputs/{e}.npy')
    counter=collections.Counter(gene_names)
    pos={k:j for j,k in enumerate(gene_names) if k and counter[k]==1}
    mask=np.array([i for i,name in enumerate(gene_names) if name in reserved])
    close(mask+1,np.loadtxt(root/f'exclude{e}.txt',dtype=int))
    si=np.array([j for j,s in enumerate(f['symbol']) if s in pos and f['unique'][j]])
    ti=np.array([pos[f['symbol'][j]] for j in si])
    ll=[pos[k] for k in markers if k in pos]
    p=pr[:,si];hist=history[:,si];sg=original.sign.values[si]
    assert len(si)>=.5*5141

    assert n==cohorts.loc[int(e),'n'] and g==len(gene_names)
    events=np.load(root/f'work/events{e}.npz')
    assert set(np.unique(events['y']))<={0,1}
    close(events['si'],si);Y=events['y'].astype(bool)
    assert Y.shape==(24,len(si))

    pred={}
    tables=[]
    for key,base,total in [('', 'digest',12),('A','secondaryHash',3),('B','extraHash',3)]:
        q=np.load(root/f'work/forecasts{key}{e}.npz')
        digest=frame(f'results/{base}{e}.csv')
        assert set(q.files)==set(digest.method) and len(q.files)==len(digest)==total
        assert set(digest.study.astype(str))=={e} and not set(pred).intersection(q.files)
        for row in digest.itertuples():
            z=q[row.method]
            assert z.shape==(24,14,len(si)) and z.min()>=-1e-14 and z.max()<=1+1e-14
            assert sha(np.round(z,10).astype('<f8').tobytes())==row.digest
            pred[row.method]=z
        q.close()
        tab=frame(f'results/scores{key}{e}.csv')
        assert set(tab.study.astype(str))=={key+e} and len(tab)==24*total
        assert set(tab.method)==set(digest.method)
        assert set(tab.scope)==({'locked'} if key else {'new'})
        tables.append(tab)
    s=pd.concat(tables).set_index(['draw','method'])
    assert len(s)==432 and s.index.is_unique
    summary=frame(f'results/predicted{e}.csv').set_index(['draw','method'])
    assert len(summary)==288 and summary.index.is_unique
    shared=['Projected','Flat','CodeSensitivity','OddsProjected','GeneProjection']
    common=pred['Flat'].mean(-1)
    rate_max=max(np.max(abs(pred[k].mean(-1)-common)) for k in shared)
    assert rate_max<1.e-11
    mae_max=max(np.max(abs(s.xs(k,level='method').mae-s.xs('Flat',level='method').mae)) for k in shared)
    assert mae_max<1.e-11
    spl=frame(f'results/splits{e}.csv').set_index('draw')
    tests=read(f'ext/validation{e}.txt').splitlines()
    assert len(tests)==len(spl)==24
    perm=np.random.default_rng(540000+int(e))
    sessions=[];rows=[];pmax=smax=0.
    for j in range(24):
        rp=perm.permutation(n)
        test=rp[:12];aux=rp[12:18]
        sessions.append((set(test),set(aux)))
        tag,*numbers=tests[j].split()
        assert tag==f'd{j}Y'
        close([int(v)-1 for v in numbers],test)
        row=spl.loc[j+1]
        assert not(set(test)&set(aux)) and row.overlap==0
        assert row.n==n and row.mapped==len(si) and row.IL17genes==len(ll)
        assert sha(test.astype('<i4').tobytes())==row.testDigest and sha(aux.astype('<i4').tobytes())==row.auxDigest
        testmat=mat[:,test,:].reshape(24,g).copy()
        testmat[:,mask]=0
        keep=(testmat*1_000_000.0>=testmat.sum(axis=1)[:,None]).sum(axis=0)>=12
        rb=root/f'fit/validation{e}_d{j}Y_q.bin'
        bh,lfc,stat=np.fromfile(rb,dtype='<f8').reshape(3,g)
        assert np.isfinite(bh).all() and min(bh)>=0 and max(bh)<=1
        assert (bh[~keep]==1).all() and (lfc[~keep]==0).all()
        ok=rb.with_suffix('.ok').read_text().strip().split()
        assert ok==[e,tag,'12',str(keep.sum()),str(sum(bh<=.05))],(ok,keep.sum())
        y=(bh[ti]<=.05)&(np.sign(lfc[ti])==sg)
        assert set(np.unique(sg))=={-1,1} and np.array_equal(y,Y[j])
        xx=mat[:,aux,:].astype(float)
        change=np.log2(xx/xx.sum(2,keepdims=True)*1e6+.5)

        m=predictions(p,hist,change[0]-change[1],-1,ti,ll,sg)
        assert set(m)==set(pred)
        for method,v in m.items():
            orig=pred[method][j]
            pmax=max(pmax,abs(v-orig).max());close(v,orig)

            if method in names:
                close(summary.loc[(j+1,method),'rate'],v.mean())
            # Check the recorded array for exact tie preservation. The
            # independent calculations also verify all continuous losses.
            labels=['observed','forecast','brier','mae','bias','auc']
            values=scores(orig,y)

            close(np.mean((v-y)**2),values[2])
            close(np.mean(abs(v.mean(axis=1)-np.mean(y))),values[3])
            refer=s.loc[(j+1,method),labels].to_numpy(float)
            close(values,refer)
            smax=max(smax,np.nanmax(abs(values-refer)))
            rows.append(dict(study=e,draw=j+1,method=method,**dict(zip(labels,values))))
    def stats(a,b):
        items=[len(m[a]&k[b]) for m,k in itertools.permutations(sessions,2)]
        return [min(items),np.mean(items),max(items),sum(q>0 for q in items)]
    result=dict(timing,n=n,genes=len(si),markers=len(ll),draws=24,digests=18,rate_max=rate_max,mae_max=mae_max,prediction_max=pmax,score_max=smax,
        same_draw_overlap=0,unique_test=len(set.union(*(m[0] for m in sessions))),unique_aux=len(set.union(*(m[1] for m in sessions))),
        unique_both=len(set.union(*(m[0] for m in sessions))&set.union(*(m[1] for m in sessions))))
    for a,b0,name in [(0,0,'test'),(0,1,'test_aux'),(1,1,'aux')]:
        result.update({name+'_'+k:v for k,v in zip(['min','mean','max','nonzero_ordered_pairs'],stats(a,b0))})
    print('PASS',e,result)
    return result,rows

def evaluate(rows):
    tests=['Gene','Main','Stack']
    eps=1.e-10
    ans=[]
    for e in files:
        y=rows[rows.study==e].set_index(['method','draw'])
        def mat(m):
            return y.xs(m)[['brier','mae']].sort_index().to_numpy()
        pp=mat('Projected')
        diffs=np.stack([pp-mat(m) for m in tests],axis=2)
        joint=(diffs < -eps).all(axis=(1,2))
        meta=dict(study=e,domain=cohorts.loc[int(e),'domain'],first=int(joint[0]),
                  mean24=int((diffs.mean(axis=0)<-eps).all()),joint_wins=int(joint.sum()),
                  majority=int(joint.sum()>12))
        for k,m in enumerate(tests):
            for j,metric in enumerate(['brier','mae']):
                for stat,val in [('first',diffs[0,j,k]),('mean',diffs[:,j,k].mean())]:
                    meta[f'{stat}_{metric}_{m}']=val
        ans.append(meta)
    details=pd.DataFrame(ans)
    details.to_csv(out/'joint_study.csv',index=False)
    def decision(df,kind):
        return df[kind].sum()>=np.ceil(2*len(df)/3) and (df.filter(regex='^'+kind.split('24')[0]+'_').mean()<-eps).all()
    threshold=int(np.ceil(2*len(ans)/3))
    overall=decision(details,'first')
    stable=overall and decision(details,'mean24') and details.majority.sum()>=threshold
    print('Primary:',overall,'Stable:',stable,'Needed:',threshold,flush=True)
    print(details.iloc[:,:6].to_string(index=False))
if __name__=='__main__':
    audit_stack()
    results=[];allrows=[]
    for e in files:
        r,rows=audit(e)
        results.append(r);allrows.extend(rows)
    assert len(allrows)==5*24*18
    pd.DataFrame(results).to_csv(out/'checks55.csv',index=False,float_format='%.15g')
    table=pd.DataFrame(allrows)
    table.to_csv(out/'scores55.csv',index=False,float_format='%.15g')
    evaluate(table)
