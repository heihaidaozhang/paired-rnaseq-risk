"""All prediction and evaluation paths consume the immutable V54 rules."""
from project import *
from stack import names,fit
import shutil
from scipy.special import expit,logit
def ids():
    return pd.read_csv('plan/cohorts.csv',dtype=str).study.tolist()
def odds(p,m):
    a=logit(np.clip(p,1e-15,1-1e-15))
    lo=np.full_like(m,-90.);hi=-lo
    for _ in range(55):
        off=(lo+hi)*.5
        lt=expit(a+off[...,None]).mean(-1)<m
        lo=np.where(lt,off,lo);hi=np.where(lt,hi,off)
    x=expit(a+off[...,None]);assert abs(x.mean(-1)-m).max()<1e-11
    return x
def lock(e):
    external(e,'A')
    create(e)
    with np.load(W/('forecasts'+e+'.npz')) as f, np.load(W/('forecastsA'+e+'.npz')) as p:
        w=pd.read_csv('plan/weights.csv')
        assert w.method.tolist()==names and np.max(abs(w.weight-fit(pd.read_csv('plan/gram.csv').values.reshape(5,len(names),len(names)))))<1e-6
        stack=sum(b*f[k] for k,b in zip(w.method,w.weight) if b>0)
        target=p['Flat'].mean(2)
        oddsvec=odds(f['Main'],target)
        t,c=params();a=c['Main']
        counter=project(expit(logit(f['Main'])+2*a[3]),target)
        xx=dict(Stack=stack,OddsProjected=oddsvec,CodeSensitivity=counter)
    np.savez(W/('forecastsB'+e+'.npz'),**xx)
    u=[dict(study=e,method=m,digest=digest(v.round(10).astype('<f8'))) for m,v in xx.items()]
    save(u,'extraHash'+e)
def hashes():
    return [P('results/parameters.csv'),B/'refit51.R',B/'payload/frozen_source.npz',*sorted(P('plan').glob('*')), *sorted(P('code').glob('*.py'))]+[R/(n+e+'.csv') for e in ids() for n in ['digest','secondaryHash','extraHash','predicted','splits']]
def lockall():
    assert not list(P('fit').glob('validation*'))
    assert not P('locks/all.txt').exists()
    for e in ids():lock(e)
    manifest=''.join(sha(p)+'  '+p.relative_to(P.cwd()).as_posix()+'\n' if p.is_absolute() else sha(p)+'  '+p.as_posix()+'\n' for p in hashes())
    dump('locks/all.txt',datetime.datetime.now(datetime.timezone.utc).isoformat()+'\n'+manifest)
    print('Ready',sha('locks/all.txt'))
def checks():
    for r in P('locks/all.txt').read_text().splitlines()[1:]:
        h,k=r.split('  ',1);assert sha(k)==h,k
    for e in ids():
        verify(e)
        for tag,n in zip(['','A','B'],['digest','secondaryHash','extraHash']):
            with np.load(W/('forecasts'+tag+e+'.npz')) as f:
                for row in pd.read_csv(R/(n+e+'.csv')).itertuples():
                    assert digest(f[row.method].round(10).astype('<f8'))==row.digest
def scoreall():
    checks()
    for e in ids():
        evaluate(e,'A')
        y=np.load(W/('events'+e+'.npz'))['y'].astype(float)
        for k in 'AB':score(k+e,y,'locked')
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='lock':lockall()
    elif mode=='fit':
        checks()
        for e in ids():runfit(e)
    elif mode=='score':scoreall()
    else:raise ValueError(mode)
