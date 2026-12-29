"""Small cohort, zero local auxiliary measurements, anchored to original reference rules."""
from target import *
def small(e,lock):
    root=P('geo54/inputs')
    n,f=map(int,(root/(e+'.cfg')).read_text().split()[2:4]);assert 12<=n<18
    labels=np.load(root/(e+'.npy'))
    ok=~pd.Series(labels).duplicated(keep=False).values
    lookup={g:j for j,g in enumerate(labels) if g and ok[j]}
    si=np.array([j for j,g in enumerate(F['symbol']) if F['unique'][j] and g in lookup])
    ti=np.array([lookup[F['symbol'][j]] for j in si]);assert len(si)>.5*5141
    p,h=source(si);q=params()[1]['Source']
    v=expit(q[0]+q[1]*logit(p).clip(-6,6)/2+q[2]*logit(h)/2)
    preds={k:np.broadcast_to(val,(24,14,len(ti))) for k,val in zip(['Frozen','History','Source'],[p,h,v])}
    if lock:
        for d in ['ext','fit','locks']:P(d).mkdir(exist_ok=True)
        for k in ['bin','cfg']:shutil.copyfile(root/(e+'.'+k),P('ext')/(e+'.'+k))
        sys.path.insert(0,str(B/'frozen/v51'))
        from markers43 import markerindex
        with chdir(B):mask=markerindex(labels)[1]
        np.savetxt('exclude'+e+'.txt',np.array(mask)+1,fmt='%d')
        dump('ext/validation'+e+'.txt',''.join('d%dY '%j+' '.join(str(t+1) for t in a)+'\n' for j,(a,b) in enumerate(layout(e,n))))
        np.savez(W/('forecasts'+e+'.npz'),**preds)
        save([dict(study=e,n=n,mapped=len(si),method=m,forecast=x.mean(),digest=digest(x.round(10).astype('<f8'))) for m,x in preds.items()],'digest'+e)
        rows=[P('ext')/k for k in [e+'.bin',e+'.cfg','validation'+e+'.txt']]+[P('exclude'+e+'.txt'),root/(e+'.npy'),R/'parameters.csv',R/('digest'+e+'.csv'),B/'refit51.R',*sorted(P('code').glob('*.py'))]
        assert not any(P('fit').glob('validation'+e+'*'))
        dump('locks/'+e+'.txt',datetime.datetime.now(datetime.timezone.utc).isoformat()+'\n'+''.join(sha(k)+'  '+k.as_posix()+'\n' for k in rows))
        print('Source only',e,n,len(si));return
    runfit(e)
    y=[]
    for j in range(24):
        m=np.fromfile('fit/validation'+e+'_d%dY_q.bin'%j).reshape(3,-1)[:,ti]
        y.append(((m[0]<=.05)&(m[1]*F['sg'][si]>0)).astype(float))
    score(e,np.array(y),'small')
if __name__=='__main__':small('277961',sys.argv[1]=='lock')