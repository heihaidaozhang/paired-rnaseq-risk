"""Execute from V56 with V55 set to the completed upstream directory."""
from analysis56 import *
import subprocess,shutil
root=P.cwd()
sys.path.insert(0,str(V/'code'))
os.chdir(V)
import model as m
from study import params
from project import project
pars=params()
sys.path.insert(0,str(V/'base52/frozen/v51'))
from markers43 import markerindex
os.chdir(root)
inputs=P('psoriasis/inputs')
e1,e2,e3='66511','67785','63980'
pairs=[(e1,e2,'remote'),(e2,e1,'remote'),(e1,e1,'local6'),(e2,e2,'local6'),(e3,e3,'local12')]
def filesha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def specs(e):
    n,d=map(int,(inputs/(e+'.cfg')).read_text().split()[2:4])
    assert n=={e1:12,e2:14,e3:27}[e]
    x=np.fromfile(inputs/(e+'.bin'),dtype='<i4').reshape(2*n,d)
    labels=np.load(inputs/(e+'.npy'))
    assert len(labels)==d and x.min()>=0
    keep=~pd.Series(labels).duplicated(keep=False).values
    ix={g:i for i,g in enumerate(labels) if g and keep[i]}
    rng=np.random.default_rng(560000+int(e))
    order=np.asarray([rng.permutation(n) for _ in range(24)])
    return n,x,labels,ix,order
def args(t,a,design):
    n,x,labels,ix,o=data[t]
    r,z,_,jx,v=data[a]
    shared=data[e2 if t==e1 else e1][3] if design=='local6' else jx
    si=np.array([i for i,g in enumerate(m.F['symbol']) if g in ix and g in jx and g in shared and m.F['unique'][i]])
    assert len(si)>=2571,len(si)
    symbols=m.F['symbol'][si]
    ti=np.array([ix[g] for g in symbols]);ai=np.array([jx[g] for g in symbols])
    mid=[jx[g] for g in m.IL if g in jx];assert len(mid)>0
    tests={'remote':o[:,:12],'local6':o[:,6:12],'local12':o[:,6:18]}[design]
    aux=v[:,:6]
    assert a!=t or all(len(set(u)&set(w))==0 for u,w in zip(tests,aux))
    return si,ti,ai,mid,tests,aux
def forecasts(t,a,design):
    si,ti,ai,mid,tests,aux=args(t,a,design)
    n,z,*_=data[a];features=[]
    for u in aux:
        c=z[np.r_[u,n+u]].astype(float)
        y=np.log2(c*1e6/c.sum(1,keepdims=True)+.5)
        d=y[:6]-y[6:];h=d[:,ai]*m.F['sg'][si]
        gene=(h.mean(0)/np.sqrt((h.var(0,ddof=1)+.25)/6)).clip(-6,6)
        features.append([1.,d[:,mid].mean(),(gene>1).mean(),*gene])
    p,h=m.source(si)
    allf=m.predict(dict(features=np.array(features),p=p,h=h),*pars)
    rate=np.median([allf[k].mean(-1) for k in ['Source','Marker','Gene','Coherence','Bit2']],0)
    allf['Projected']=project(allf['Main'],rate)
    weights=pd.read_csv(V/'plan/weights.csv')
    allf['Stack']=sum(b*allf[k] for k,b in zip(weights.method,weights.weight) if b>0)
    return {k:allf[k] for k in baselines}
def plan():
    for folder in ['ext','fit','scratch','locks']:P(folder).mkdir(exist_ok=True)
    assert not list(P('fit').glob('*'))
    for t in data:
        for end in ['.cfg','.bin']:shutil.copyfile(inputs/(t+end),P('ext')/(t+end))
        with m.chdir(V/'base52'):mask=markerindex(data[t][2])[1]
        np.savetxt('exclude'+t+'.txt',np.array(mask)+1,fmt='%d')
        jobs=[]
        for e,a,design in pairs:
            if e!=t:continue
            si,ti,ai,mid,tests,aux=args(t,a,design)
            print(t,a,design,len(si),len(mid),len(mask),flush=True)
            jobs.extend([design+str(i)+'Y '+' '.join(map(str,u+1))+'\n' for i,u in enumerate(tests)])
            f=forecasts(t,a,design);run(t,design,f)
        (P('ext')/('validation'+t+'.txt')).write_text(''.join(jobs),newline='\n')
    paths=sorted([*D.glob('hash*.csv'),*D.glob('plan*.csv'),*inputs.glob('*.*'),*P('ext').glob('*'),*root.glob('exclude*.txt'),*map(P,['decision.py','transport.py','analysis56.py','plan/protocol.md'])])
    lines=[filesha(p)+'  '+p.resolve().relative_to(root).as_posix() for p in paths]
    for k in ['base52/refit51.R','base52/payload/frozen_source.npz','results/parameters.csv','plan/weights.csv','expected/summary.csv','code/model.py','code/project.py','code/study.py']:
        lines.append(filesha(V/k)+'  V55/'+k)
    (P('locks')/'predictions.sha256').write_text('\n'.join(lines)+'\n',newline='\n')
def verify():
    for line in P('locks/predictions.sha256').read_text().splitlines():
        h,k=line.split('  ',1)
        assert filesha(V/k[4:] if k.startswith('V55/') else k)==h,k
def fit():
    verify()
    if list(P('fit').glob('*')):raise ValueError("Fit requires empty directory")
    cmd=['Rscript','--vanilla',str(V/'base52/refit51.R'),'validation']
    env={**os.environ,'R_LIBS':str(V/'lib')}
    workers=[subprocess.Popen(cmd+[str(i),'3','q',*data.keys()],env=env) for i in range(3)]
    assert [w.wait() for w in workers]==[0]*3
    assert len(list(P('fit').glob('*.ok')))==120
def scoreall():
    verify()
    for t,a,design in pairs:
        si,ti,ai,mid,tests,aux=args(t,a,design);y=[]
        for j,test in enumerate(tests):
            file=P(f'fit/validation{t}_{design}{j}Y_q.bin')
            assert file.with_suffix('.ok').exists()
            z=np.fromfile(file).reshape(3,-1)[:,ti]
            y.append((z[0]<=.05)&(z[1]*m.F['sg'][si]>0))
        run(t,design,forecasts(t,a,design),np.array(y))
    summarize()
if __name__=='__main__':
    data={e:specs(e) for e in [e1,e2,e3]}
    {'plan':plan,'fit':fit,'score':scoreall,'verify':verify}[sys.argv[1]]()
