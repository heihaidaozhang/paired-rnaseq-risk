"""Independent reconstruction from paired input counts, prior coefficients and edgeR fits.

Run after completing the corresponding pipeline. No model or scoring module is imported.
"""
from pathlib import Path
from collections import Counter
from functools import lru_cache
import os, csv, hashlib, argparse, json, math
import numpy as np
from scipy.special import expit,logit

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
V=Path(os.getenv('V55',str(ROOT/'upstream'))).resolve()
HIST={'151243':20,'155176':20,'193309':27,'311770':24,'330551':19}
NEW={'66511':12,'67785':14,'63980':27}
PATCH={'66511':'67785','67785':'66511'}
TASKS=[('remote',e,a) for e,a in PATCH.items()]+[('local6',e,e) for e in PATCH]+[('local12','63980','63980')]
MARKERS='IL17A IL17F IL19 IL36G DEFB4A CXCL1 CXCL2 CXCL8 CCL20 LCN2 PI3 S100A7 S100A8 S100A9'.split()
EXCLUDE=set(('RPLP0 RPL13A RPS18 PPIA TBP HPRT1 GUSB YWHAZ PTPRC CD3D CD3E CD79A LST1 TYROBP '
             'PECAM1 VWF EMCN KDR RAMP2 CDH5 COL1A1 COL1A2 COL3A1 DCN LUM FAP EPCAM KRT8 KRT18 KRT19 KRT7 MUC1 '
             'MKI67 TOP2A BIRC5 UBE2C CDC20 CCNB1 CA9 SLC2A1 LDHA VEGFA BNIP3 PDK1 HBA1 HBA2 HBB ALAS2 GYPA AHSP '
             'ISG15 IFIT1 IFIT3 MX1 OAS1 STAT1').split())
FROZEN=dict(np.load(V/'base52/payload/frozen_source.npz'))
EPS=1e-10

def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as h:
        return list(csv.DictReader(h))

BETAS={r['term']:[float(x) for k,x in r.items() if k.startswith('b') and x]
       for r in rows(V/'results/parameters.csv') if r['omitted']=='All'}
WEIGHTS={r['method']:float(r['weight']) for r in rows(V/'plan/weights.csv') if float(r['weight'])>0}
assert set(WEIGHTS)=={'History','Frozen','Main'}
EXCLUDE.update((V/'base52/random43.txt').read_text().split())

@lru_cache(None)
def get(e):
    old=e in HIST
    base=V if old else ROOT
    inputs=(V/'geo54/inputs') if old else (ROOT/'psoriasis/inputs')
    meta=(inputs/(e+'.cfg')).read_text().split()
    n=int(meta[2])
    assert n==(HIST if old else NEW)[e]
    names=np.load(inputs/(e+'.npy')).tolist()
    assert len(names)==int(meta[3])
    multiple=Counter(names)
    mapping={v:u for u,v in enumerate(names) if v and multiple[v]==1}
    mask=[j+1 for j,v in enumerate(names) if v in EXCLUDE]
    assert mask==list(map(int,(base/f'exclude{e}.txt').read_text().split()))
    counts=np.memmap(inputs/(e+'.bin'),mode='r',dtype='<i4',shape=(2,n,len(names)))
    assert np.min(counts)>=0
    assert hashlib.sha256((inputs/(e+'.bin')).read_bytes()).digest()==hashlib.sha256((base/'ext'/(e+'.bin')).read_bytes()).digest()
    rng=np.random.default_rng((540000 if old else 560000)+int(e))
    perm=np.array([rng.permutation(n) for _ in range(24)])
    return mapping,counts,perm

def layout(design,e,a):
    old=e in HIST
    target,counts,tr=get(e)
    source,aux,ar=get(a)
    keep=set(target)&set(source)
    if design=='local6':
        keep &= set(get(PATCH[e])[0])
    loc=[i for i,g in enumerate(FROZEN['symbol']) if FROZEN['unique'][i] and g in keep]
    assert len(loc)>=2571
    symbols=FROZEN['symbol'][loc]
    ti=np.array([target[g] for g in symbols])
    ai=np.array([source[g] for g in symbols])
    markers=np.array([source[g] for g in MARKERS if g in source])
    assert markers.size
    tests={'historic':tr[:,:12],'remote':tr[:,:12],'local6':tr[:,6:12],'local12':tr[:,6:18]}[design]
    training=ar[:,12:18] if old else ar[:,:6]
    file=(V if old else ROOT)/'ext'/f'validation{e}.txt'
    jobs={z[0]:[int(x)-1 for x in z[1:]] for z in map(str.split,file.read_text().splitlines())}
    assert len(jobs)==(48 if e in PATCH else 24)
    split=rows(V/'results'/f'splits{e}.csv') if old else []
    for j,(aux_ids,eval_ids) in enumerate(zip(training,tests)):
        assert len(set(aux_ids))==6 and len(set(eval_ids))==len(eval_ids)
        assert a!=e or set(aux_ids).isdisjoint(eval_ids)
        assert jobs[('d' if old else design)+str(j)+'Y']==eval_ids.tolist()
        if old:
            for field,ids in [('auxDigest',aux_ids),('testDigest',eval_ids)]:
                assert hashlib.sha256(ids.astype('<i4').tobytes()).hexdigest()==split[j][field]
    return np.array(loc),ti,ai,markers,training,tests

def project(matrix,lower,upper):
    """Project by solving each free-coordinate system, without bisection."""
    out=matrix.copy()
    n=out.shape[1]
    for i,row in enumerate(matrix):
        total=row.sum()
        if lower<=total<=upper:
            continue
        # Reflect downward adjustments into upward ones.
        reflect=total>upper
        vec=1-row if reflect else row
        target=n-upper if reflect else lower
        free=np.ones(n,dtype=bool)
        adjusted=np.ones(n)
        while free.any():
            shift=(target-(n-free.sum())-vec[free].sum())/free.sum()
            remain=(vec+shift)<1
            if np.array_equal(free,remain):
                adjusted[free]=vec[free]+shift
                break
            assert not np.any(remain & ~free)
            free=remain
        out[i]=1-adjusted if reflect else adjusted
    return out

def base_models(e,a,aux_ids,loc,ai,markers):
    counts=get(a)[1][:,aux_ids,:].astype(float)
    logcpm=np.log2(counts*1e6/counts.sum(2,keepdims=True)+.5)
    pairdiff=logcpm[0]-logcpm[1]
    local=pairdiff[:,ai]*FROZEN['sg'][loc]
    z=local.mean(0)/np.sqrt((local.var(0,ddof=1)+.25)/6)
    signed=z.clip(-6,6)/2
    frac=(z>1).mean()
    coh=4*frac-2
    dx=-1. if e in HIST else 1.
    marker=pairdiff[:,markers].mean()/3
    y0=FROZEN['y'][:,loc].astype(float)
    history=(y0.sum(0)+.5-y0)/14
    frozen=FROZEN['p'][:,loc]
    x=logit(frozen).clip(-6,6)/2
    h=logit(history)/2
    cut=sum(frac>=val for val in BETAS['breaks2'])
    models={'Frozen':frozen,'History':history}
    for name,features in [('Source',[]),('Gene',[signed]),('Marker',[marker]),('Diagnosis',[dx]),
                          ('Coherence',[coh]),('Main',[dx,marker,signed,coh]),
                          ('Bit2',[float(cut==i) for i in (1,2,3)])]:
        b=BETAS[name]
        linear=b[0]+b[1]*x+b[2]*h
        assert len(features)==len(b)-3
        for v,u in zip(b[3:],features):
            linear=linear+v*u
        models[name]=expit(linear)
    models['Stack']=sum(weight*models[key] for key,weight in WEIGHTS.items())
    models['Ensemble']=sum(models[k] for k in ['Diagnosis','Marker','Gene','Coherence'])/4
    totals=np.median([models[k].sum(1) for k in ['Source','Marker','Gene','Coherence','Bit2']],axis=0)
    models['Projected']=np.vstack([project(row[None,:],target,target) for row,target in zip(models['Main'],totals)])
    return {k:np.ascontiguousarray(models[k]) for k in ('Source','Coherence','Gene','Main','Stack','Ensemble','Projected')}

def labels(e,idx,design,ti,loc,m,alternative=None):
    folder,n=(V if e in HIST else ROOT,get(e)[1].shape[2]) if alternative is None else alternative
    path=folder/'fit'/f'validation{e}_{"d" if e in HIST else design}{idx}Y_q.bin'
    ok=path.with_suffix('.ok').read_text().split()
    assert ok[0]==e and int(ok[2])==m
    q,fold,stat=np.fromfile(path,dtype='<f8').reshape(3,-1)
    assert (q<=.05).sum()==int(ok[4]) and len(q)==n
    assert np.isfinite(q).all() and q.min()>=0 and q.max()<=1
    return (q[ti]<=.05)&(np.sign(fold[ti])==FROZEN['sg'][loc])&(fold[ti]!=0)

def prior_width(omit):
    # Use the upstream first-assignment scores, independent of the V56 summary.
    errors=[]
    for e in HIST:
        if e==omit:
            continue
        s=next(v for v in rows(V/'results'/f'scores{e}.csv') if v['method']=='Coherence' and v['draw']=='1')
        errors.append(abs(float(s['bias'])))
    result=math.ceil(1000*max(errors))/1000
    if omit not in HIST:
        assert result==.209
    return result

def curves(c,r):
    n=c.shape[1]
    # Increment in the two Brier score terms if a gene changes from 0 to 1.
    neg=(c*c-r*r).mean(0)
    pos=((1-c)**2-(1-r)**2).mean(0)
    inc=np.sort(pos-neg)[::-1]
    br=(neg.sum()+np.insert(inc.cumsum(),0,0))/n
    t=np.arange(n+1)
    ab=sum(abs(t-x.sum())-abs(t-z.sum()) for x,z in zip(c,r))/(n*len(c))
    return np.vstack((br,ab))

def choices(m,width):
    n=m['Gene'].shape[1]
    center=m['Coherence'].sum()/(14*n)
    lo,hi=max(0,math.floor(n*(center-width))),min(n,math.ceil(n*(center+width)))
    allcurves=np.stack([curves(m['Projected'],m[k]) for k in ('Main','Gene','Stack')])
    extrema=allcurves.max(0)
    eligible=(extrema<-EPS).all(axis=0)
    adopt=eligible[lo:hi+1].all()
    reverse=(curves(m['Gene'],m['Projected'])[:,lo:hi+1]<-EPS).all()
    assert not (adopt and reverse)
    out=dict(n=n,center=center,radius=width,lo=lo,hi=hi,certifiable_counts=int(eligible.sum()),
             decision='adopt' if adopt else 'reject' if reverse else 'undecided',
             maxB=extrema[0,lo:hi+1].max(),maxA=extrema[1,lo:hi+1].max())
    p=dict(m)
    p['Gated']=m['Projected'] if adopt else m['Gene']
    for k in ('Main','Gene'):
        p['Safe'+k]=project(m[k],lo,hi)
        d=p['Safe'+k]-m[k]
        out['moved'+k]=int((np.max(abs(d),axis=1)>EPS).sum())
        out['boundB'+k]=(d*d).mean()
        out['boundA'+k]=abs(d.sum(1)).mean()/n
    for k,name in [('Gene','PoolGene'),('SafeGene','PoolSafe')]:
        p[name]=np.tile(p[k].sum(0)/14,(14,1))
    return p,out

def losses(p,y):
    err=p-y
    return dict(brier=np.sum(err*err)/err.size,mae=np.sum(abs(err.sum(1)))/err.size)

def ranks(v,y):
    # Count pairwise wins via positive/negative empirical distributions.
    scores=np.sort(v)
    pos=np.sort(v[y])
    n,k=len(scores),len(pos)
    if k==0:
        return np.nan,0.,0.
    c,counts=np.unique(pos,return_counts=True)
    above=n-scores.searchsorted(c,side='right')
    at_least=n-scores.searchsorted(c)
    tied=at_least-above
    ap=(counts*np.cumsum(counts[::-1])[::-1]/at_least).sum()/k
    hits=np.dot(counts,np.clip((100-above)/tied,0,1))
    negatives=np.sort(v[~y])
    wins=negatives.searchsorted(c)+negatives.searchsorted(c,side='right')
    roc=np.dot(counts,wins)/(2*k*(n-k)) if k<n else np.nan
    return roc,ap,hits/100

def metrics(p,y):
    rankrows=[ranks(v,y) for v in (p[:1] if np.array_equal(p[0],p[1]) and (p==p[0]).all() else p)]
    auc,ap,p100=np.mean(rankrows,axis=0)
    expected=sum(p.sum(1))/len(p)
    dispersion=np.mean(p*p)-np.mean(p.mean(0)**2)
    return dict(expected=expected,auc=auc,ap=ap,p100=p100,
                lift=p100/y.mean() if y.any() else np.nan,disp=dispersion,**losses(p,y))

def compare(record,d,stats):
    for k,val in d.items():
        if isinstance(val,str):
            assert record[k]==val,(k,val,record[k])
        elif np.isnan(val):
            assert not record[k] or np.isnan(float(record[k]))
        else:
            delta=abs(float(record[k])-float(val))
            stats[k]=max(stats.get(k,0),delta)
            export=(k in ('expected','lift') or (k=='observed' and 'draws' in record))
            assert delta<=(6e-8 if export else 2e-10),(record.get('study'),record.get('method'),record.get('draw'),k,val,record[k],delta)

def process(design,e,a):
    loc,ti,ai,markers,training,tests=layout(design,e,a)
    width=prior_width(e)
    def table(key):
        return rows(ROOT/'results'/f'{key}{design}{e}.csv')
    scores={(int(z['draw']),z['method']):z for z in table('scores')}
    decisions={int(z['draw']):z for z in table('decisions')}
    widths={(int(z['draw']),z['method'],float(z['radius'])):z for z in table('widths')}
    stats={}
    assert (len(scores),len(decisions),len(widths))==(288,24,216)
    if e in HIST:
        saved=np.load(V/'work'/f'events{e}.npz')['y']
    else:
        pre={int(z['draw']):z for z in table('plan')}
    for j,ids in enumerate(training):
        m=base_models(e,a,ids,loc,ai,markers)
        runs={w:choices(m,w) for w in (width,.05,.1,1.)}
        candidates,d=runs[width]
        if e not in HIST:
            compare(pre[j+1],d,stats)
        y=labels(e,j,design,ti,loc,len(tests[j]))
        if e in HIST:
            assert np.array_equal(saved[j],y)
        meta=dict(study=e,draw=j+1,design=design,n=len(y),rate=y.mean(),observed=int(y.sum()),covered=int(d['lo']<=y.sum()<=d['hi']))
        compare(decisions[j+1],{**d,**meta},stats)
        for name,p in candidates.items():
            compare(scores[j+1,name],{**metrics(p,y),**meta},stats)
        for w in (.05,.1,1.):
            cand,limits=runs[w]
            for name in ('Gated','SafeGene','SafeMain'):
                check=losses(cand[name],y)
                check.update(decision=limits['decision'],covered=int(limits['lo']<=y.sum()<=limits['hi']))
                compare(widths[j+1,name,w],check,stats)
    return dict(study=e,auxiliary_study=a,design=design,n=len(loc),draws=len(tests),
                outcome_patients=tests.shape[1],distinct_outcome_sets=len(set(tuple(sorted(u)) for u in tests)),
                score_rows=len(scores),width_rows=len(widths),max_errors=stats)

def processing():
    e,a='67785','66511'
    loc,ti,ai,markers,training,tests=layout('remote',e,a)
    m=base_models(e,a,training[0],loc,ai,markers)
    alt=ROOT/'scratch/alternative'
    names=np.load(ROOT/'psoriasis/alt/67785.npy').tolist()
    check=(alt/'ext/validation67785.txt').read_text().split()
    assert check[0]=='remote0Y' and [int(z)-1 for z in check[1:]]==tests[0].tolist()
    assert [i+1 for i,g in enumerate(names) if g in EXCLUDE]==list(map(int,(alt/'exclude67785.txt').read_text().split()))
    freq=Counter(names)
    mapping={g:i for i,g in enumerate(names) if g and freq[g]==1}
    keep=[i for i,g in enumerate(FROZEN['symbol'][loc]) if g in mapping]
    keep_alt=[mapping[g] for g in FROZEN['symbol'][loc[keep]]]
    y=labels(e,0,'remote',ti,loc,12)[keep]
    y2=labels(e,0,'remote',keep_alt,loc[keep],12,(alt,len(names)))
    changed=int((y!=y2).sum())
    raw={(r['source'],r['method']):r for r in rows(ROOT/'results/processing.csv')}
    assert len(raw)==14
    err={}
    for key,events in [('deposited',y),('NCBI',y2)]:
        for name,p in m.items():
            compare(raw[key,name],dict(shared=len(events),calls=int(events.sum()),flipped=changed,
                                        **metrics(p[:,keep],events)),err)
    return dict(shared=len(y),deposited=int(y.sum()),NCBI=int(y2.sum()),flipped=changed,
                lost=int((y&~y2).sum()),gained=int((~y&y2).sum()),max_errors=err)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    ap=argparse.ArgumentParser()
    ap.add_argument('scope',choices=['historic','new','processing'])
    args=ap.parse_args()
    if args.scope=='processing':
        (HERE/'processing.json').write_text(json.dumps(processing(),indent=2)+'\n',encoding='utf8')
        print('PASS processing')
        raise SystemExit
    tasks=[('historic',e,e) for e in HIST] if args.scope=='historic' else TASKS
    report=[]
    for design,e,a in tasks:
        report.append(process(design,e,a))
        print('PASS',design,e,flush=True)
    (HERE/(args.scope+'.json')).write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
