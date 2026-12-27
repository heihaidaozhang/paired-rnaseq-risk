"""Optional historical reconstruction. No V52 study or target file is used.
See DEVELOPMENT.md for scope, software, memory, source access and attribution.
"""
from pathlib import Path as P
from email.utils import parsedate_to_datetime
from urllib.error import HTTPError
import argparse,csv,gzip,hashlib,os,re,shutil,subprocess,sys,time,urllib.request
import numpy as np
import pandas as pd
from scipy.special import stdtr

ROOT=P('work/development')
def sha(f):
    h=hashlib.sha256()
    with f.open('rb') as file:
        for b in iter(lambda:file.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def seed(e):
    return int(hashlib.sha256(e.encode('ascii')).hexdigest()[:8],16)
def code(study):
    e=study.removeprefix('TCGA-').removeprefix('GSE')
    assert re.fullmatch('[A-Z]{4}|[0-9]{5,6}',e)
    return e
def wait_time(response,attempt):
    # Respect explicit Retry-After values in either seconds or HTTP-date format.
    value=response.headers.get('Retry-After','').strip()
    if value.isdecimal():return max(1,int(value))
    if value:
        try:return max(1,int(parsedate_to_datetime(value).timestamp()-time.time())+1)
        except (TypeError,ValueError,OverflowError):pass
    return 120*(2**attempt)
def acquire(cache,book,fetch):
    for r in book:
        n=r.file
        assert re.fullmatch(r'([CI][0-9]{5,6}|C[A-Z]{4})\.(gz|txt)',n)
        f=cache/n
        if not f.exists() and fetch:
            assert r.url.startswith(('https://www.ncbi.nlm.nih.gov/geo/','https://gdc.xenahubs.net/download/'))
            print('Retrieving',r.study,r.kind,flush=True)
            temp=f.with_suffix('.part')
            for i in range(5):
                try:
                    request=urllib.request.Request(r.url,headers={'User-Agent':'paired-rnaseq-risk/52 (historical public count retrieval)'})
                    with urllib.request.urlopen(request,timeout=240) as response,temp.open('wb') as o:
                        shutil.copyfileobj(response,o,1024**2)
                    break
                except HTTPError as exc:
                    if i==4 or exc.code not in (429,500,502,503,504):raise
                    delay=wait_time(exc,i)
                    print('HTTP',exc.code,'waiting',delay,'seconds before retrying',r.study,flush=True)
                    time.sleep(delay)
                except OSError:
                    if i==4:raise
                    time.sleep(30*(i+1))
            if sha(temp)!=r.sha256:raise ValueError('Source revision for '+n+'. Retain the historical audit inputs.')
            temp.replace(f)
            time.sleep(1 if r.study.startswith('GSE') else 62)
        if not f.is_file():raise FileNotFoundError('Missing '+n+'. Use the original cache or --fetch.')
        if f.stat().st_size!=r.bytes or sha(f)!=r.sha256:raise ValueError('Changed archive for '+n)
def columns(e,cache,ids):
    assert len(ids)==len(set(ids))
    d={}
    if e.isdigit():
        records=(cache/f'I{e}.txt').read_text(encoding='utf8').split('^SAMPLE = ')[1:]
        for r in records:
            s=r.splitlines()[0].strip()
            if s not in ids:continue
            title=re.search(r'!Sample_title = (.*)',r)[1].strip()
            if e=='77314':
                key,kind=re.fullmatch(r'Patient (\d+) (Normal|Tumor)',title).groups()
                assert 'diagnosis: '+kind+'\n' in r
                tumor=kind=='Tumor'
            elif e=='156451':
                arm,key=re.fullmatch(r'([NT])(\d+)-RNA',title).groups()
                tumor=arm=='T'
                assert 'tissue: '+('Tumor' if tumor else 'Native tissue')+'\n' in r
            elif e=='144269':
                key,kind=re.match(r'pat (\d+) (tumor|non-tumor)',title).groups()
                assert 'tumor/non-tumor: '+kind+'\n' in r
                tumor=kind=='tumor'
            elif e=='138485':
                key,kind=re.search(r'isolate: zfh([0-9]+)(AP|A)',r).groups()
                assert title.endswith('_'+key) and (kind=='AP')==title.startswith('Non Tumor')
                tumor=kind=='A'
            else:raise ValueError(e)
            d.setdefault(key,{}).setdefault(tumor,[]).append(s)
    else:
        for s in ids:
            if s[13:15] not in ('01','11'):continue
            assert re.fullmatch(r'TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-(01|11)[A-Z]',s)
            d.setdefault(s[:12],{}).setdefault(s[13:15]=='01',[]).append(s)
    pairs=[a for k,a in sorted(d.items()) if len(a)==2 and all(len(v)==1 for v in a.values())]
    selected=[a[t][0] for t in (True,False) for a in pairs]
    assert len(set(selected))==len(selected)
    return selected
def recover(r,cache,payload):
    e=code(r.study)
    f=cache/f'C{e}.gz'
    with gzip.open(f,'rt') as g:ids=g.readline().strip().split('\t')[1:]
    selected=columns(e,cache,ids)
    assert len(selected)==2*r.historicalPairs
    take=set(selected)
    df=pd.read_csv(f,sep='\t',usecols=lambda k:k in take,dtype=float)
    assert set(df)==take
    raw=df[selected].to_numpy(dtype=np.float64)
    if not e.isdigit():
        raw=np.exp2(raw)-1
    assert np.isfinite(raw).all() and np.max(abs(raw-raw.round()))<1e-4
    assert np.min(raw)>=0 and np.max(raw)<2**31
    m=raw.round().astype('int64')
    if not e.isdigit():
        proj=np.load(payload/'development_groups.npy',allow_pickle=False)
        assert proj.shape==(len(m),) and proj.min()==0 and proj.max()==r.historicalGenes
        t=np.zeros((r.historicalGenes+1,m.shape[1]),dtype='int64')
        np.add.at(t,proj,m)
        m=t[1:]
    assert m.shape==(r.historicalGenes,2*r.historicalPairs) and m.max()<2**31
    C=m.astype('<i4')
    base=ROOT/'ext'/e
    C.T.copy().tofile(base.with_suffix('.bin'))
    assert sha(base.with_suffix('.bin'))==r.matrixSHA256,(r.study,'count matrix')
    return C
def selection(C,first,discovery):
    n=C.shape[1]//2
    a=C[:,np.r_[first,n+first]]
    v=np.log2(1+a/a.sum(0)*1e6)
    x=(v[:,:18]-v[:,18:])[:,np.isin(first,discovery)]
    sd=x.std(1,ddof=1)
    t=np.sqrt(12)*x.mean(1)/np.maximum(sd,1e-12)
    p=2*stdtr(11,-abs(t))
    keep=sd>1e-10
    p[~keep]=2
    order=np.sort(p[keep])
    passing=np.flatnonzero(order<=.05*np.arange(1,len(order)+1)/len(order))
    ix=np.flatnonzero(p<=(order[passing[-1]] if len(passing) else -1))
    return ix,np.sign(t[ix]).astype('int8')
def design(C,r,index):
    e=code(r.study)
    t=ROOT/'ext'/e
    n,d=r.historicalPairs,r.historicalGenes
    np.savetxt(t.with_suffix('.ix'),np.arange(1,d+1),fmt='%d')
    lines=[]
    for j in range(24):
        u=np.random.default_rng([41,seed(e),j]).permutation(n)
        first,discovery,valid=map(np.sort,(u[:18],u[:12],u[18:30]))
        assert not np.intersect1d(first,valid).size
        lines.append((first,valid))
        ix,sg=selection(C,first,discovery)
        info=index.loc[(r.study,j)]
        assert len(ix)==info.genes and (len(ix)>=200)==info.included
        np.savez(ROOT/'lists'/f'{e}_{j}.npz',ix=ix,sg=sg)
    data=''.join(' '.join(map(str,row[k]+1))+'\n' for k in (0,1) for row in lines)
    t.with_suffix('.sets').write_bytes(data.encode('ascii'))
    assert sha(t.with_suffix('.sets'))==r.assignmentSHA256
    t.with_suffix('.cfg').write_bytes(f'{e} 24 {n} {d} {d} 48\n'.encode())
    print(r.study,'matrix, assignments, selection sizes verified',flush=True)
def fit(r):
    e=code(r.study)
    env=dict(os.environ)
    env.update(R_LIBS_USER=str(P('lib').resolve()),OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    p=P('scripts/count41.R').resolve()
    assert sha(p)=='31dc3da27969823ef252dd6b6f46a01f933f94f523cc742b732b81c0639ec636'
    with (ROOT/'logs'/f'{e}.txt').open('a') as f:
        subprocess.run(['Rscript','--vanilla',str(p),'both','1',e],cwd=ROOT,check=True,
                       stdout=f,stderr=subprocess.STDOUT,env=env)
    print(r.study,'48 historical assays',flush=True)
def extract(payload):
    rows=pd.read_csv(payload/'development_index.csv')
    parts=[]
    for r in rows.itertuples():
        e=code(r.study)
        j=r.split
        def get(i):
            f=ROOT/'fit'/f'{e}_{i}q.bin'
            assert f.with_suffix('.ok').is_file()
            return np.fromfile(f,dtype='<f8').reshape(6,-1)
        with np.load(ROOT/'lists'/f'{e}_{j}.npz',allow_pickle=False) as q:ix,sg=q['ix'],q['sg']
        z=(get(j+1)[2,ix]*sg).clip(-12,12)
        v=get(j+25)
        y=((v[0,ix]<=.05)&(v[1,ix]*sg>0)).astype('uint8')
        assert r.genes==len(z) and r.sampled==min(len(z),1600)
        sel=np.random.default_rng([41,seed(e),j,77]).choice(len(z),r.sampled,replace=False)
        sub=sel[np.lexsort((y[sel],z[sel]))]
        parts.append((z[sub],y[sub],int(y.sum())))
    z=np.concatenate([a for a,_,_ in parts])
    y=np.concatenate([b for _,b,_ in parts])
    rebuilt=np.array([k for _,_,k in parts])
    assert len(z)==len(y)==550561
    np.savez_compressed(ROOT/'development_scores.npz',z=z,y=y)
    sampled=np.add.reduceat(y.astype(int),rows['first'].to_numpy(int))
    with np.load(payload/'development_scores.npz',allow_pickle=False) as ref:
        err=np.max(abs(ref['z']-z))
        count=np.count_nonzero(ref['y']!=y)
    print('Maximum sorted statistic difference',err,'differences in sorted labels',count,
          'mismatches in split event counts',sum(rebuilt!=rows.rebuiltHits))
    # Sorting removes row identifiers. A rank exchange between tied or near-tied
    # z values can shift individual label positions without changing the original calls.
    rows['rebuiltHits']=rebuilt
    rows['sampledHits']=sampled
    rows.to_csv(ROOT/'development_index.csv',index=False,float_format='%.17g')
    if err>5e-11 or count or not (rebuilt==pd.read_csv(payload/'development_index.csv').rebuiltHits).all():
        raise ValueError('Historical reconstruction differs. Retain the fixed coefficients and inspect the outputs.')
if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--input-cache',type=P,help='Original files with names from development_sources.csv')
    cli.add_argument('--fetch',action='store_true',help='Fetch the missing public inputs into the local working directory.')
    cli.add_argument('--payload',type=P,default=P('payload'))
    cli.add_argument('stages',nargs='+',choices=['prepare','fit','extract'])
    args=cli.parse_args()
    if not __debug__ or sys.byteorder!='little':raise SystemExit('Use a little-endian interpreter with assertions enabled.')
    if args.input_cache and args.fetch:raise ValueError('Supply a cache or choose --fetch.')
    cache=args.input_cache or ROOT/'raw'
    payload=args.payload
    for folder in ['raw','logs','ext','fit','lists']:(ROOT/folder).mkdir(exist_ok=True,parents=True)
    h=pd.read_csv(payload/'development_matrices.csv')
    assert len(h)==h.study.nunique()==15 and h.historicalPairs.sum()==788
    if 'prepare' in args.stages:
        book=pd.read_csv(payload/'development_sources.csv')
        assert len(book)==19 and book.file.is_unique
        acquire(cache,book.itertuples(),args.fetch)
        index=pd.read_csv(payload/'development_splits.csv').set_index(['study','split'])
        assert len(index)==360 and index.index.is_unique
        for r in h.itertuples():design(recover(r,cache,payload),r,index)
    if 'fit' in args.stages:
        subprocess.run(['Rscript','--vanilla','scripts/verify_environment.R'],check=True)
        for r in h.itertuples():
            e=code(r.study)
            assert sha(ROOT/'ext'/f'{e}.bin')==r.matrixSHA256
            assert sha(ROOT/'ext'/f'{e}.sets')==r.assignmentSHA256
            fit(r)
    if 'extract' in args.stages:extract(payload)
