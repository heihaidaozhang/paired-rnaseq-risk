"""Secondary rate consensus. Never replace the original predictions."""
from target import *
def project(p,m):
    lo=np.full_like(m,-1.);hi=lo+2
    for _ in range(42):
        t=(lo+hi)/2
        below=(p+t[...,None]).clip(0,1).mean(-1)<m
        lo=np.where(below,t,lo);hi=np.where(below,hi,t)
    u=(p+t[...,None]).clip(0,1)
    assert np.max(abs(u.mean(-1)-m))<1.e-11
    return u
def create(e):
    x=np.load(W/('forecasts'+e+'.npz'))
    m=np.median([x[t].mean(-1) for t in ['Source','Marker','Gene','Coherence','Bit2']],0)
    g=project(x['Gene'],m);p=project(x['Main'],m)
    a={'Projected':p,'GeneProjection':g,'Flat':np.broadcast_to(m[...,None],g.shape)}
    np.savez(W/('forecastsA'+e+'.npz'),**a)
    rows=[dict(study=e,method=k,digest=digest(v.round(10).astype('<f8'))) for k,v in a.items()]
    save(rows,'secondaryHash'+e)
    dump('locks/secondary'+e+'.txt',datetime.datetime.now(datetime.timezone.utc).isoformat()+'\n'+sha('plan/Exploratory.md')+'  plan/Exploratory.md\n'+sha(R/('secondaryHash'+e+'.csv'))+'  results/secondaryHash'+e+'.csv\n'+sha('code/project.py')+'  code/project.py\n')
def run(e):
    y=old_labels(prepare(e)) if e in L else np.load(W/('events'+e+'.npz'))['y'].astype(float)
    assert y.shape[0]==24
    score('A'+e,y,'secondary')
if __name__=='__main__':
    for e in sys.argv[2:]:
        if sys.argv[1]=='create':create(e)
        else:run(e)