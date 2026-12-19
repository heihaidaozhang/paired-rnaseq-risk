from outer import *
from meta import meta
from markers43 import markerindex
import pandas as pd,re,json
new=['181143','292059']
def load(e):
    a=meta(e)
    assert a.gsm.is_unique and a.title.is_unique
    if e=='181143':
        f=Path('geo/GSE181143_count_data.csv.gz')
        a['id']=a['donor id'];a['visit']=a['timepoint']
        a['col']=a.title.str.extract(r'\[(.*)\]')[0].str.replace('^([0-9])',r'X\1',regex=True)
        end,start='6','0'
        names=pd.read_csv(f,nrows=0).columns[1:]
    else:
        f=Path('geo/GSE292059_counts_raw.tsv.gz')
        a['col']=a.title
        names=pd.read_csv(f,nrows=0).columns[1:]
    assert a.col.is_unique and set(names)==set(a.col) and names.is_unique
    if e=='292059':
        a=a[a.visit.isin(['visit01','visit14'])].copy()
        a['id']=a.donorid
        assert a.groupby('id')[['Sex','treatment']].nunique().max().max()==1
        end,start='visit14','visit01'
    c=pd.crosstab(a.id,a.visit)
    eligible=sorted(c.index[(c[start]==1)&(c[end]==1)])
    x,y=[a[a.visit==v].set_index('id').loc[eligible] for v in [end,start]]
    if e=='181143':
        assert (x.Sex==y.Sex).all() and (x.site==y.site).all()
        print(x.site.value_counts(),flush=True)
    else:print(x.treatment.value_counts())
    n=len(eligible)
    assert n=={'181143':150,'292059':135}[e]
    cols=list(x.col)+list(y.col)
    assert len(set(cols))==2*n
    gene=[];rows=[]
    for z in pd.read_csv(f,index_col=0,keep_default_na=False,sep=',',chunksize=1200):
        gene.extend(z.index)
        r=z[cols].to_numpy()
        assert np.isfinite(r).all() and (r>=0).all() and np.max(r)<2**31 and (r==np.rint(r)).all()
        rows.append(r.astype('int32'))
    M=np.concatenate(rows,axis=0)
    assert M.sum(0).min()>0
    assert len(set(hashlib.sha256(x.tobytes()).hexdigest() for x in M.T))==2*n
    if e=='292059':
        from markers43 import symbols
        gene=symbols(gene,'ens')
    mask=markerindex(gene)[1]
    assert len(mask)>0
    print(e,n,M.shape,len(mask),flush=True)
    return M,mask
def prepare(e):
    M,mask=load(e)
    d,n=M.shape;n//=2
    M.T.tofile(f'ext/{e}.bin')
    np.savetxt(f'exclude{e}.txt',np.array(mask)+1,fmt='%d')
    np.savetxt(f'ext/{e}.ix',np.arange(1,d+1),fmt='%d')
    rng=np.random.default_rng([50,int(e),2]);s=rng.permutation(n)
    D=s[:12];m=(n-12)//12
    A=np.array([rng.permutation(s[12:])[:12*m].reshape(m,12) for _ in range(4)])
    for a in A:assert len(set(np.r_[D,a.ravel()]))==12*(m+1)
    b=list(A.reshape(-1,12));v=[D]+[np.r_[D,row[:6]] for row in b]+b
    sets(e,v,n,d,1+len(b))
    np.savez(f'layout{e}.npz',D=D,A=A)
def verify():
    for row in Path('external.lock').read_text().splitlines():
        h,p=row.split('  ',1)
        assert h==filehash(p),p
def materialize():
    Path('ext').mkdir(exist_ok=True)
    for e in new:prepare(e)
def rebuild():
    from get40 import get
    from acquire import get as counts
    Path('geo').mkdir(exist_ok=True)
    shutil.copy2(root/'geo/gene.gz','geo/gene.gz')
    for e in new:get('S'+e);get('I'+e);counts(e)
    materialize();verify()
if __name__=='__main__':
    if sys.argv[1]=='lock':
        assert not Path('external.lock').exists()
        materialize()
        files=['validation.md','external.py','count48.R','markers43.py','meta.py','random43.txt','outer.py','analysis50.py','geo/gene.gz','extract.py','acquire.py']
        for e in new:
            files.extend([f'geo/I{e}.txt',f'geo/S{e}.txt',f'exclude{e}.txt'])
            files.extend(sorted(str(p.as_posix()) for p in Path('geo').glob(f'GSE{e}*.gz')))
            files.extend(sorted(str(p.as_posix()) for p in Path('ext').glob(f'{e}.*')))
        Path('external.lock').write_text(''.join(filehash(p)+'  '+p+'\n' for p in files))
    elif sys.argv[1]=='prepare':materialize()
    elif sys.argv[1]=='rebuild':rebuild()
    else:
        verify()
        for stage in ['inputs','panels']:runr(new,stage,int(sys.argv[1]),'new'+stage)
        verify()
        print('Completed external fits')

