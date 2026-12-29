"""From a completed run: python new_audit.py /path/to/V54 [197056 157194 268958].
Independent post-hoc audit. Writes aggregate tables only, beside this script.
Use original file mtimes for an internal timing check. This is not a timestamp authority.
"""
from pathlib import Path
import datetime as dt
import csv,hashlib,re,sys,collections,itertools,os
for k in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[k]='1'
import numpy as np,pandas as pd
from scipy.special import expit
out=Path(__file__).resolve().parent
root=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else out.parents[1]
b=root/'base52'
files=sys.argv[2:] or [e for e in ('197056','157194','268958') if (root/f'locks/{e}.txt').exists()]
assert files
def sha(x):return hashlib.sha256(x).hexdigest()
def close(a,b,tol=1e-10):
    assert np.allclose(a,b,atol=tol,rtol=0,equal_nan=True),np.nanmax(abs(np.array(a)-np.array(b)))
def read(path):return (root/path).read_text(encoding='utf8')
def utc(x):return dt.datetime.fromtimestamp(x,dt.timezone.utc).isoformat()
def frame(path):return pd.read_csv(root/path,float_precision='round_trip')
def verifylock(e):
    ts, *rows=read(f'locks/{e}.txt').splitlines()
    stamp=dt.datetime.fromisoformat(ts).timestamp()
    checked=0
    for line in rows:
        h,k=line.split('  ',1)
        if k.replace('\\','/').endswith('/base52/refit51.R'):k='base52/refit51.R'
        p=Path(k)
        assert not p.is_absolute() and '..' not in p.parts
        assert sha((root/p).read_bytes())==h,(e,p.name)
        checked+=1
    assert len(rows)>=10
    generated=(root/f'work/forecasts{e}.npz').stat().st_mtime
    assert generated<=stamp+.01
    binaries=[root/f'fit/validation{e}_d{j}Y_q.bin' for j in range(24)]
    earliest=min(p.stat().st_mtime for p in binaries)
    latest=max(p.with_suffix('.ok').stat().st_mtime for p in binaries)
    assert earliest>=stamp,(e,stamp-earliest)
    return dict(study=e,manifest_files=checked,prediction_utc=utc(generated),lock_utc=ts,earliest_QL_write_utc=utc(earliest),latest_QL_ok_utc=utc(latest),lag_seconds=round(earliest-stamp,4))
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
    return m

def audit(e):
    timing=verifylock(e)
    dim=read(f'ext/{e}.cfg').split()
    n,g=map(int,dim[2:4])
    mat=np.fromfile(root/f'ext/{e}.bin',dtype='<i4').reshape(2,n,g)
    assert mat.min()>=0 and mat.sum(2).min()>0
    assert len({sha(r.tobytes()) for v in mat for r in v})==2*n
    names=np.load(root/f'geo54/inputs/{e}.npy')
    counter=collections.Counter(names)
    pos={k:j for j,k in enumerate(names) if k and counter[k]==1}
    mask=np.array([i for i,name in enumerate(names) if name in reserved])
    close(mask+1,np.loadtxt(root/f'exclude{e}.txt',dtype=int))
    si=np.array([j for j,s in enumerate(f['symbol']) if s in pos and f['unique'][j]])
    ti=np.array([pos[f['symbol'][j]] for j in si])
    ll=[pos[k] for k in markers if k in pos]
    p=pr[:,si];hist=history[:,si];sg=original.sign.values[si]
    assert len(si)>=.5*5141
    q=np.load(root/f'work/forecasts{e}.npz');events=np.load(root/f'work/events{e}.npz')
    close(events['si'],si);Y=events['y'].astype(bool)
    assert Y.shape==(24,len(si))
    digest=frame(f'results/digest{e}.csv')
    assert set(q.files)==set(digest.method) and len(q.files)==len(digest)==12
    pred={}
    for row in digest.itertuples():
        z=q[row.method]
        assert z.shape==(24,14,len(si)) and z.min()>=0 and z.max()<=1
        assert sha(np.round(z,10).astype('<f8').tobytes())==row.digest
        pred[row.method]=z
    summary=frame(f'results/predicted{e}.csv').set_index(['draw','method'])
    s=frame(f'results/scores{e}.csv').set_index(['draw','method'])
    assert len(summary)==len(s)==288 and set(s.scope)=={'new'}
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
        m=predictions(p,hist,change[0]-change[1],-1 if e=='157194' else 1,ti,ll,sg)
        for method,v in m.items():
            orig=pred[method][j]
            pmax=max(pmax,abs(v-orig).max());close(v,orig)
            close(summary.loc[(j+1,method),'rate'],v.mean())
            labels=['observed','forecast','brier','mae','bias','auc']
            values=scores(orig,y)
            refer=s.loc[(j+1,method),labels].to_numpy(float)
            close(values,refer)
            smax=max(smax,np.nanmax(abs(values-refer)))
            rows.append(dict(study=e,draw=j+1,method=method,**dict(zip(labels,values))))
    def stats(a,b):
        items=[len(m[a]&k[b]) for m,k in itertools.permutations(sessions,2)]
        return [min(items),np.mean(items),max(items),sum(q>0 for q in items)]
    result=dict(timing,n=n,genes=len(si),markers=len(ll),draws=24,digests=12,prediction_max=pmax,score_max=smax,
        same_draw_overlap=0,unique_test=len(set.union(*(m[0] for m in sessions))),unique_aux=len(set.union(*(m[1] for m in sessions))),
        unique_both=len(set.union(*(m[0] for m in sessions))&set.union(*(m[1] for m in sessions))))
    for a,b0,name in [(0,0,'test'),(0,1,'test_aux'),(1,1,'aux')]:
        result.update({name+'_'+k:v for k,v in zip(['min','mean','max','nonzero_ordered_pairs'],stats(a,b0))})
    print('PASS',e,result)
    return result,rows
if __name__=='__main__':
    results=[];allrows=[]
    for e in files:
        r,rows=audit(e)
        results.append(r);allrows.extend(rows)
        pd.DataFrame(results).to_csv(out/'new_checks.csv',index=False,float_format='%.15g')
        pd.DataFrame(allrows).to_csv(out/'new_scores.csv',index=False,float_format='%.15g')