"""Build paired inputs and preassign every patient role. No endpoint evaluation."""
import os
from pairing import *
import tarfile,hashlib
sys.path.insert(0,str(P('frozen/v51').resolve()))
from markers43 import info,markerindex,symbols
from jobs51 import write
from seal import digest,seal,stamp
def read_count_matrix(e,cols):
 p=counts_path(e)
 if e=='244679':
    raw=P('metadata/I244679.txt').read_text(encoding='utf8')
    files={x.splitlines()[0]:re.search('Sample_supplementary_file_1 = (.*)',x)[1].split('/')[-1] for x in raw.split('^SAMPLE = ')[1:]}
    data=[];names=None
    with tarfile.open(p,'r:') as t:
        assert len(files)==len(set(files.values()))==48 and set(files.values())==set(t.getnames())
        for col in cols:
            member=t.getmember(files[col]);assert member.isfile()
            with gzip.GzipFile(fileobj=t.extractfile(member)) as f:
                a=pd.read_csv(f,sep=r'\s+',dtype=str,keep_default_na=False,quoting=3)
            assert a.shape[1]==4 and a.columns[-1]==files[col].split('_')[1],(a.shape,a.columns[-1])
            if names is None:names=a.iloc[:,:3]
            else:assert names.equals(a.iloc[:,:3])
            data.append(pd.to_numeric(a.iloc[:,3]).to_numpy())
    return names.iloc[:,0].to_numpy(),np.stack(data),names.iloc[:,1].to_numpy()
 if e=='283313':
    p=P('work/xlsx283313.tsv')
    d={x.splitlines()[0]:re.search('Sample_description = Library name: (.*)',x)[1] for x in P('metadata/I283313.txt').read_text(encoding='utf8').split('^SAMPLE = ')[1:]}
    h=p.open().readline().strip().split('\t')[1:];assert set(h)==set(d.values()) and len(d)==len(h)
    cols=[d[x] for x in cols]
 else:h=header(e)
 assert len(set(cols))==len(cols) and set(cols)<=set(h)
 # A subset of one matrix is loaded, preserving all native features.
 idx=[h.index(k)+1 for k in cols];N=0;parts=[];names=[]
 for df in pd.read_csv(p,sep=delim(e),header=None,skiprows=1,usecols=[0]+idx,keep_default_na=False,chunksize=1200,dtype={0:str}):
    names.append(df[0].astype(str).to_numpy())
    a=df.loc[:,idx].to_numpy()
    assert a.dtype.kind in 'fiu' and np.isfinite(a).all() and a.min()>=0 and a.max()<2**31 and np.equal(a,np.floor(a)).all(),(e,N)
    parts.append(a.T.astype('<i4'));N+=len(df)
 return np.concatenate(names),np.concatenate(parts,axis=1),None
def convert_names(e,ids,custom):
 if e in ['137143','116006','193677']:
    assert all(str(i).isdigit() for i in ids)
    return np.array(symbols(ids,'GeneID'),dtype='U')
 if e=='244679':
    # Exact supplied names have priority. Fill blank/unrecognised names only using a unique stable ID.
    en=symbols(ids,'ens');valid=set(info().Symbol)
    source=set(np.load('source/frozen_predictions.npz')['symbol'])
    return np.array([s if s in valid or s in source else x for s,x in zip(custom,en)],dtype='U')
 return np.array(symbols(ids,'ens'),dtype='U')
def assignments(e,n):
 jobs={};rng=np.random.default_rng([51,int(e),0]);v=rng.permutation(n)
 if e in cohorts:
    D=v[:12];A=[v[12:108].reshape(8,12)]+[rng.permutation(v[12:])[:96].reshape(8,12) for _ in range(7)]
    rng=np.random.default_rng([51,int(e),12]);rep=np.array([rng.permutation(n)[:108].reshape(9,12) for _ in range(24)])
    meta={'D':D,'A':np.array(A),'redraw':rep,'unused':v[108:]}
    jobs['main']=[('0D',D)];jobs['redraw']=[];jobs['influ']=[]
    def one(key,j,d,x):
        assert len(np.unique(np.r_[d,x.ravel()]))==108
        if key=='redraw':jobs[key].append((str(j)+'D',d))
        for k,row in enumerate(x):
            jobs[key].extend([(f'{j}P{k}',np.r_[d,row[:6]]),(f'{j}Y{k}',row)])
    for j,x in enumerate(A):one('main',j,D,x)
    for j,x in enumerate(rep):one('redraw',j,x[0],x[1:])
    if n>108:
        for j in range(96):
            k,r=divmod(j,12)
            b=A[0][k].copy();b[r]=v[108]
            assert len(np.unique(np.r_[D,b]))==24
            if r<6:jobs['influ'].append((f'{j}P{k}',np.r_[D,b[:6]]))
            jobs['influ'].append((f'{j}Y{k}',b))
 else:
    m=(n//12)*12
    A=[v[:m].reshape(-1,12)]+[rng.permutation(n)[:m].reshape(-1,12) for _ in range(23)]
    meta={'A':np.array(A)}
    jobs['bridge']=[(f'{j}Y{k}',row) for j,x in enumerate(A) for k,row in enumerate(x)]
 for key,lst in jobs.items():
    assert len(set(i[0] for i in lst))==len(lst)
    write(key,e,lst)
 np.savez(f'work/design{e}.npz',**meta)
 return {k:len(v) for k,v in jobs.items()}
def prepare(e):
 a,_=pairs(e)
 cols=a.col_A.tolist()+a.col_B.tolist()
 ids,counts,custom=read_count_matrix(e,cols);n=len(a);d=len(ids)
 assert np.all(counts==np.floor(counts)) and np.isfinite(counts).all() and counts.min()>=0 and counts.max()<2**31
 X=np.ascontiguousarray(counts,dtype='<i4')
 assert X.shape==(2*n,d)
 sig=[hashlib.sha256(x.tobytes()).hexdigest() for x in X]
 assert len(set(sig))==2*n and (X.sum(1)>0).all()
 P(f'work/columns{e}.txt').write_text('\n'.join(sig)+'\n',encoding='utf8')
 names=convert_names(e,ids,custom);assert len(names)==d
 _,mask=markerindex(names);assert len(mask)>=2
 X.tofile(f'ext/{e}.bin')
 P(f'ext/{e}.cfg').write_text(f'{e} 1 {n} {d} {d} 1\n')
 np.savetxt(f'exclude{e}.txt',np.array(mask)+1,fmt='%d')
 np.save(f'work/symbol{e}.npy',names)
 cov={}
 if e in targets:
    f=np.load('source/frozen_predictions.npz')
    ok=pd.Series(names);ok=(~ok.duplicated(keep=False)&ok.ne('')).to_numpy()
    lookup={g:i for i,g in enumerate(names) if ok[i]}
    si=np.array([k for k,g in enumerate(f['symbol']) if f['unique'][k] and g in lookup],dtype=int)
    ti=np.array([lookup[f['symbol'][k]] for k in si],dtype=int)
    assert len(set(ti))==len(ti) and not set(mask)&set(ti)
    np.savez(f'work/map{e}.npz',si=si,ti=ti)
    cov={'coverage':len(si)/len(f['symbol']),'mapped':len(si)}
 jobs=assignments(e,n)
 q=dict(study=e,rows=d,n=n,cols=2*n,excluded=len(mask),annotated=int((names!='').sum()),unique_raw=len(set(ids)),min_depth=int(X.sum(1).min()),max_depth=int(X.sum(1).max()),**cov,**jobs)
 P(f'work/qc{e}.json').write_text(json.dumps(q))
 print('QC',q,flush=True)
if __name__=='__main__':
 for e in sys.argv[1:] or series:prepare(e)
