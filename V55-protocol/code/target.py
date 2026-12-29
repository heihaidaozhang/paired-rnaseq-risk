from study import *
import datetime,subprocess
def external(e,diagnosis):
    x=prepare(e,diagnosis)
    print(e,diagnosis,x['n'],len(x['si']),x['split'][0]['IL17genes'])
    predict_dump(x,params())
    root=P('geo54/inputs')
    for d in ['ext','fit','locks']:P(d).mkdir(exist_ok=True)
    for typ in ['bin','cfg']:shutil.copyfile(root/(e+'.'+typ),P('ext')/(e+'.'+typ))
    sys.path.insert(0,str(B/'frozen/v51'))
    from markers43 import markerindex
    labels=np.load(root/(e+'.npy'))
    with chdir(B):
        mask=markerindex(labels)[1]
    np.savetxt('exclude'+e+'.txt',np.array(mask)+1,fmt='%d')
    shutil.copyfile(W/('plan'+e+'.txt'),'ext/validation'+e+'.txt')
    rows=[P('ext')/k for k in [e+'.bin',e+'.cfg','validation'+e+'.txt']]+[P('exclude'+e+'.txt'),root/(e+'.npy'),R/'parameters.csv',R/('digest'+e+'.csv'),R/('predicted'+e+'.csv'),R/('splits'+e+'.csv'),B/'refit51.R',*sorted(P('plan').glob('*')),*sorted(P('code').glob('*.py'))]
    stamp=datetime.datetime.now(datetime.timezone.utc).isoformat()
    assert not any(P('fit').glob('validation'+e+'*'))
    dump('locks/'+e+'.txt',stamp+'\n'+''.join(sha(p)+'  '+p.as_posix()+'\n' for p in rows))
    print('locked',stamp)
def verify(e):
    for l in P('locks/'+e+'.txt').read_text().splitlines()[1:]:
        h,k=l.split('  ');assert sha(k)==h,k
def runfit(e,n=3):
    verify(e)
    with (P('logs')/(e+'.log')).open('w') as f:
        tasks=[subprocess.Popen(['Rscript','--vanilla',str(B/'refit51.R'),'validation',str(j),str(n),'q',e],stdout=f,stderr=subprocess.STDOUT) for j in range(n)]
        rc=[p.wait() for p in tasks];assert not any(rc),rc
def evaluate(e,diagnosis):
    verify(e)
    x=prepare(e,diagnosis);labels=[]
    q=np.load(W/('forecasts'+e+'.npz'))
    for row in pd.read_csv(R/('digest'+e+'.csv')).itertuples():
        assert digest(q[row.method].round(10).astype('<f8'))==row.digest
    for j in range(24):
        p=P(f'fit/validation{e}_d{j}Y_q.bin')
        assert p.with_suffix('.ok').exists()
        v=np.fromfile(p).reshape(3,-1)[:,x['ti']]
        labels.append(((v[0]<=.05)&(v[1]*F['sg'][x['si']]>0)).astype(float))
    y=np.array(labels)
    score(e,y,'new')
    np.savez_compressed(W/('events'+e+'.npz'),y=y.astype('u1'),si=x['si'])
if __name__=='__main__':
    action=sys.argv[1]
    for spec in sys.argv[2:]:
        e,d=spec.split(':')
        if action=='lock':external(e,d)
        if action=='run':runfit(e);evaluate(e,d)
        if action=='score':evaluate(e,d)