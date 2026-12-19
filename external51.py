from jobs51 import *
from meta import meta
from markers43 import markerindex
import pandas as pd,re
new=['93326','150961']
def prep(e):
    a=meta(e)
    assert a.gsm.is_unique and a.title.is_unique
    f=next(P('geo').glob('GSE'+e+'*gz'))
    x=pd.read_csv(f,index_col=0,sep='\t',keep_default_na=False)
    a['col']=a.title.str.split(' ').str[0]
    assert x.columns.is_unique and a.col.is_unique and set(x.columns)==set(a.col)
    assert all(k.kind in 'iu' for k in x.dtypes) and x.to_numpy().min()>=0 and x.to_numpy().max()<2**31
    if e=='93326':
        a=a[a.library=='NuGEN'].copy()
        id,t,end,start='patient id','compartment','Epithelium','Stroma'
    else:id,t,end,start='individual','time of sampling','52wk FU','Baseline'
    tab=pd.crosstab(a[id],a[t])
    i=sorted(tab[(tab[end]==1)&(tab[start]==1)].index)
    b,c=[a[a[t]==v].set_index(id).loc[i] for v in [end,start]]
    if e=='93326':
        assert (b.col.str.replace('_E','_S',regex=False)==c.col).all()
        removed=np.flatnonzero(b.col=='CUMC_E66').item()
    else:assert (b.gender==c.gender).all()
    n=len(i)
    assert n=={'93326':66,'150961':70}[e]
    M=x[list(b.col)+list(c.col)].to_numpy(dtype='int32')
    assert M.sum(0).min()>0 and len({hashlib.sha256(col.tobytes()).digest() for col in M.T})==2*n
    M.T.tofile(f'ext/{e}.bin')
    d=len(x)
    P(f'ext/{e}.cfg').write_text(f'{e} 1 {n} {d} {d} 1\n')
    np.savetxt(f'exclude{e}.txt',np.array(markerindex(x.index)[1])+1,fmt='%d')
    rng=np.random.default_rng([51,int(e),0])
    order=rng.permutation(n);D=order[:12]
    A=[order[12:60].reshape(4,12)]
    A.extend([rng.permutation(order[12:])[:48].reshape(4,12) for _ in range(7)])
    if e=='93326':
        assert removed not in D
        rng2=np.random.default_rng([51,int(e),1])
        pool=np.setdiff1d(order[12:],removed)
        A.extend([rng2.permutation(pool)[:48].reshape(4,12) for _ in range(8)])
    jobs=[('0D',D)]
    for j,blocks in enumerate(A):
        assert len(np.unique(np.r_[D,blocks.ravel()]))==60
        for k,row in enumerate(blocks):
            jobs.extend([(f'{j}P{k}',np.r_[D,row[:6]]),(f'{j}Y{k}',row)])
    write('test',e,jobs)
    np.savez('ext/test'+e+'.npz',D=D,A=A)
    print(e,n,d,len(jobs),len(markerindex(x.index)[1]))
def setup_ds(e):
    if e not in new:copy(e)
    path=P('ext') if e in new else (prev if e=='181143' else old)
    z=np.load(path/(('test' if e in new else 'layout')+e+'.npz'))
    write('pilot',e,[(f'0P{k}',np.r_[z['D'],x[:6]]) for k,x in enumerate(z['A'][0,:4])])
def setup():
    for e in new:prep(e)
    for e in ['154200','96783','181143']+new:setup_ds(e)
def lock():
    fs=['new51.md','external51.py','jobs51.py','refit51.R','meta.py','markers43.py','random43.txt','get51.py']
    for e in new:
        fs+=[f'geo/S{e}.txt',f'geo/I{e}.txt',f'exclude{e}.txt',f'ext/{e}.cfg',f'ext/{e}.bin',f'ext/test{e}.txt',f'ext/test{e}.npz',next(P('geo').glob('GSE'+e+'*gz')).as_posix()]
    fs.extend([f.as_posix() for f in sorted(P('ext').glob('pilot*.txt'))])
    return ''.join(digest(p)+'  '+p+'\n' for p in fs)
if __name__=='__main__':
    if sys.argv[1]=='init':
        setup();assert not P('new51.lock').exists()
        P('new51.lock').write_text(lock())
    elif sys.argv[1]=='rebuild':
        from get51 import download
        P('geo').mkdir(exist_ok=True)
        for e in new:download(e)
        setup();assert P('new51.lock').read_text()==lock()
    else:
        assert P('new51.lock').read_text()==lock()
        run('test',new,int(sys.argv[1]),'both')
        assert P('new51.lock').read_text()==lock()

