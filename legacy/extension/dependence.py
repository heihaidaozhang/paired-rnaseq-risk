"""Sensitivity of between-row covariance. No pathway significance testing."""
from outer import *
from external import new
from markers43 import symbols
import pandas as pd,json,gzip,urllib.request as net
from analysis50 import cache,out,save
library='https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=Reactome_2022'
def annotation(e,ix):
    if e in ['181143','292059']:
        path=next(Path('geo').glob(f'GSE{e}*gz'))
    else:path=next((root/'geo').glob(f'GSE{e}*gz'))
    with gzip.open(path,'rt',encoding='utf8') as f:
        next(f);names=np.array([s.split(',' if e in new else '\t')[0].strip('"') for s in f])
    if e in ['292059','96783']:names=symbols(names,'ens')
    assert len(names)==int(((Path('.') if e in new else root)/'ext'/f'{e}.cfg').read_text().split()[3])
    return names[ix]
def build(e):
    b=np.load(cache/f'indicators{e}.npz');ix=b['ix']
    if not len(ix):return
    name=annotation(e,ix)
    p=Path('geo/reactome.gmt')
    if not p.exists():p.write_bytes(net.urlopen(library,timeout=60).read())
    assert filehash(p)=='cfe1adc75aa3137ba74c1b35a3098e88ea1708b204e5edfd788092b7ef5c08f8'
    lookup={}
    for i,g in enumerate(name):
        if g:lookup.setdefault(g,[]).append(i)
    sets={}
    for row in p.read_text(encoding='utf8').splitlines():
        tag,_,*genes=row.split('\t')
        members=sorted(set(i for g in genes for i in lookup.get(g,[])))
        if 8<=len(members)<=100:sets[tag]=members
    # Choose the most represented sets using discovery only. Remove exact duplicates.
    pick={}
    for k in sorted(sets,key=lambda k:(-len(sets[k]),k)):
        if sets[k] not in pick.values():pick[k]=sets[k]
        if len(pick)==5:break
    (cache/f'modules{e}.json').write_text(json.dumps(pick))
def decompose(h):
    n=h.shape[-1]
    v=h.mean(-1).var(-1,ddof=1).mean(-1)
    diag=h.var(-2,ddof=1).mean(-1).mean(-1)/n
    off=v-diag
    return v,diag,off/v if v>0 else np.nan,off/((n-1)*diag) if n>1 and diag>0 else np.nan
def module_tests(e,h,rng):
    cats=np.floor(h.mean((0,1))*10).clip(0,9)
    sets=json.loads((cache/f'modules{e}.json').read_text())
    pool={k:np.where(cats==k)[0] for k in np.unique(cats)}
    for tag,s in sets.items():
        matches=[(pool[c],sum(cats[s]==c)) for c in np.unique(cats[s])]
        def randomset():return np.concatenate([rng.choice(a,n,replace=False) for a,n in matches])
        actual=decompose(h[:,:,s])[3]
        ref=np.array([decompose(h[:,:,randomset()])[3] for j in range(199)])
        yield dict(study=e,module=tag,rows=len(s),observed=actual,reference=np.nanmean(ref),p05=np.nanquantile(ref,.05),p95=np.nanquantile(ref,.95))
def diagnostic(e,h,rng,reps=199):
    J,m,n=h.shape;v,d,s,r=decompose(h)
    z=h.transpose(0,2,1).copy()
    null=[];sized=[]
    for _ in range(reps):
        # Destroy synchrony across rows, retaining each row's hit total in each partition.
        b=rng.permuted(z,axis=2)
        null.append(b.mean(1).var(1,ddof=1).mean())
        sub=rng.choice(n,min(n,63),replace=False)
        sized.append(decompose(h[:,:,sub])[2])
    return dict(study=e,rows=n,meanTotal=v,diagonal=d,offShare=s,meanCovRatio=r,subsetN=min(n,63),subsetMedian=np.nanmedian(sized),subset05=np.nanquantile(sized,.05),subset95=np.nanquantile(sized,.95),nullMedian=np.median(null),null95=np.quantile(null,.95),nullOverObserved=np.mean(np.array(null)>=v))
def rawcheck(e):
    loc=Path('.') if e in new else root
    b=np.load(cache/f'indicators{e}.npz');ix=b['ix'];sg=b['sg']
    if not len(ix):return
    J,m,_=np.load(loc/f'layout{e}.npz')['A'].shape
    raw=np.stack([np.fromfile(f'pvalues/{e}_{i+1}.bin')[ix] for i in range(m)])
    sign=np.stack([fit(e,2+J*m+i,loc)[1,ix]*sg>0 for i in range(m)])
    ntested,_,ndisc=map(int,(loc/'fit'/f'{e}_1q.ok').read_text().split()[3:6])
    t=.05*ndisc/ntested
    np.savez_compressed(cache/f'fixed{e}.npz',cut=t,hit=np.packbits((raw<=t)&sign,axis=1))
def main():
    rows=[];modules=[];fixed=[]
    for e in series+new:
        b=np.load(cache/f'indicators{e}.npz');n=len(b['ix'])
        if n==0:continue
        h=np.unpackbits(b['lab'],axis=2,count=n)
        rows.append(diagnostic(e,h,np.random.default_rng([50,int(e),63])))
        modules.extend(module_tests(e,h,np.random.default_rng([50,int(e),64])))
        f=np.load(cache/f'fixed{e}.npz')
        for label,H in [('BH',h[:1]),('fixed',np.unpackbits(f['hit'],axis=1,count=n)[None])]:
            v,d,s,r=decompose(H)
            fixed.append(dict(study=e,rule=label,threshold=float(f['cut']) if label=='fixed' else np.nan,rate=H.mean(),total=v,diagonal=d,share=s,meanCovRatio=r))
    save('dependence',rows);save('modules',modules);save('fixed_threshold',fixed)
if __name__=='__main__':
    if len(sys.argv)>1:
        for e in sys.argv[1:]:build(e);rawcheck(e)
    else:main()

