"""New external transport. No target outcome fitting during forecast construction."""
from design import *
folder=P('frozen_importers/inputs')
work=P('private/new')
aux={'249027':'213761','213761':'249027','147704':'147704','300278':'300278'}
sys.path.insert(0,str(v55/'base52/frozen/v51'))
from markers43 import markerindex
def read(e):
    n,d=map(int,(folder/(e+'.cfg')).read_text().split()[2:4])
    assert n=={'249027':15,'213761':14,'147704':24,'300278':24}[e]
    mat=np.memmap(folder/(e+'.bin'),mode='r',dtype='<i4',shape=(2*n,d))
    symbols=np.load(folder/(e+'.npy'))
    assert len(symbols)==d and mat.min()>=0
    valid=~pd.Series(symbols).duplicated(keep=False).values
    ix={g:i for i,g in enumerate(symbols) if g and valid[i]}
    rng=np.random.default_rng(570000+int(e))
    return mat,ix,np.stack([rng.permutation(n) for _ in range(12)])
def forecast(t):
    a=aux[t];_,ix,test=read(t);z,jx,v=read(a)
    n=len(z)//2
    si=np.array([i for i,g in enumerate(m.F['symbol']) if g in ix and g in jx and m.F['unique'][i]])
    assert len(si)>=2571,len(si)
    ti=np.array([ix[g] for g in m.F['symbol'][si]])
    ai=np.array([jx[g] for g in m.F['symbol'][si]])
    markers=[jx[g] for g in m.IL if g in jx]
    assert len(markers)>0
    ids=np.c_[v[:,:6],test[:,6:18] if t==a else test[:,:12]]
    if t==a:assert all(len(set(u))==18 for u in ids)
    features=[]
    for u in ids[:,:6]:
        raw=z[np.r_[u,n+u]].astype(float)
        y=np.log2(raw*1e6/raw.sum(1,keepdims=True)+.5)
        d=y[:6]-y[6:];h=d[:,ai]*m.F['sg'][si]
        g=(h.mean(0)/np.sqrt((h.var(0,ddof=1)+.25)/6)).clip(-6,6)
        features.append([0.,d[:,markers].mean(),(g>1).mean(),*g])
    p,h=m.source(si)
    x=dict(features=np.tile(features,(2,1)),p=p,h=h,si=si,ti=ti)
    allp=m.predict(x,*coefs)
    w=pd.read_csv(v55/'plan/weights.csv')
    allp['Stack']=sum(b*allp[k] for k,b in zip(w.method,w.weight) if b>0)
    rate=np.median([allp[k].mean(-1) for k in ['Source','Marker','Gene','Coherence','Bit2']],0)
    allp['Projected']=project(allp['Main'],rate)
    f={k:allp[k][:12] for k in ['Gene','Main','Projected','Stack','Ensemble']}
    bounds=[envelope(len(si),p.mean(),.209) for p in allp['Coherence'][:12]]
    f['SafeGene']=np.array([slab(z,*b) for z,b in zip(f['Gene'],bounds)])
    return x,ids,f,bounds
def record(out):
    work.mkdir(exist_ok=True,parents=True);out.mkdir(exist_ok=True,parents=True)
    roles=[];proof=[];pins=[]
    for e in aux:
        x,ids,f,bounds=forecast(e)
        labels=np.load(folder/(e+'.npy'))
        with m.chdir(v55/'base52'):mask=markerindex(labels)[1]
        np.savetxt(work/f'exclude{e}.txt',np.array(mask)+1,fmt='%d')
        np.savetxt(work/(e+'.txt'),ids+1,fmt='%d')
        for path in [*sorted(folder.glob(e+'.*')),work/f'exclude{e}.txt',work/(e+'.txt')]:
            pins.append(dict(study=e,file=path.name,digest=sha(path)))
        for i,u in enumerate(ids):
            roles.append(dict(study=e,auxiliary=aux[e],assignment=i+1,genes=len(x['si']),lo=bounds[i][0],hi=bounds[i][1],roles=m.digest(u.astype('<i4'))))
            for name,q in f.items():proof.append(dict(study=e,assignment=i+1,method=name,digest=m.digest(q[i].round(10).astype('<f8'))))
        print(e,aux[e],len(x['si']),len(mask),flush=True)
    for f in [P('design.py'),P('fit.R'),P('external.py'),P('evaluate.py'),P('theory/crossing.py'),P('plan/inputs.csv')]:
        pins.append(dict(study='shared',file=f.as_posix(),digest=sha(f)))
    save(pins,out/'inputs.csv');save(roles,out/'assignments.csv');save(proof,out/'predictions.csv')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions are required')
    if sys.argv[1]=='record':
        assert not list(work.glob('*.bin'))
        record(P('external'))
    if sys.argv[1]=='fit':
        record(work/'verify')
        for p in P('external').glob('*.csv'):assert sha(p)==sha(work/'verify'/p.name),p
        n=int(os.getenv('NEW_WORKERS','2'))
        for i in range(0,len(aux),n):
            es=list(aux)[i:i+n]
            tasks=[subprocess.Popen(['Rscript','--vanilla','fit.R',str(work),str(folder),str(work),e],stdout=(work/(e+'.log')).open('w'),stderr=subprocess.STDOUT) for e in es]
            assert [t.wait() for t in tasks]==[0]*len(tasks)
    if sys.argv[1]=='score':
        from evaluate import run
        run(list(aux),forecast,work,'additional','external')
