"""Independent extension. The command 'aux' processes predictors only. 'test' requires the locked prediction manifest."""
from evaluate58 import *
def work(es):
    a,z=jobs(es)
    for e in es:
        for j in range(1,n_d(e)[0]//18):
            idx=perms(e)[0][j*18:(j+1)*18]
            def add(v):
                ids=','.join(str(int(i)+1) for i in v)
                key=hashlib.sha256((e+'_fit_'+ids).encode()).hexdigest()[:24]
                path,mask=inputs(e)
                z[key]=dict(study=e,mode='fit',path=path.as_posix(),mask=mask.as_posix(),ids=ids,out='private/'+key+'.bin')
                return key
            for role,u in [('A',idx[6:12]),('B',idx[12:]),('full',idx[6:])]:
                a.append(dict(study=e,assignment=j+12,role=role,m=len(u),auxiliary=e,aux=add(idx[:6]),target=add(u),ds='-'))
        for j,t in enumerate(perms(e),1):
            key=next(r['aux'] for r in a if r['study']==e and r['assignment']==j)
            for m in [6,12]:
                a.append(dict(study=e,assignment=j,role='guide'+str(m),m=m,auxiliary=e,aux=key,target=add(t[18:18+m]),ds='-'))
    return a,z
def action(cmd,es):
    rec='external';a,z=work(es)
    if cmd=='lock':
        save(a,rec+'/roles.csv')
        save(plan(es)[1],rec+'/inputs.csv')
        score(rec,'additional',True)
        name=['model58.py','jobs.py','extended.R','extension.py','evaluate58.py','results/coefficients.json','results/calibration_cv.csv','psoriasis/prepare.py']
        save([dict(file=f,digest=sha(f)) for f in name],rec+'/lock.csv')
        return
    if cmd in ['test','score']:
        for item in pd.read_csv(rec+'/lock.csv').itertuples():
            assert sha(item.file)==item.digest,item.file
        for kind,v in [('roles',a),('inputs',plan(es)[1])]:
            file=tmp/f'ext_{kind}.csv';save(v,file)
            assert sha(file)==sha(rec+'/'+kind+'.csv'),kind
        if cmd=='score':
            score(rec,'additional');summarize('additional');return
        original=sha(rec+'/predictions.csv')
        save(a,'private/verify/roles.csv')
        score('private/verify','additional',True)
        assert sha('private/verify/predictions.csv')==original
    elif cmd!='aux':raise ValueError(cmd)
    allow={r[f] for r in a for f in (['aux','ds'] if cmd=='aux' else ['target'])}
    tasks=[]
    for mode in ['fit','ds']:
        left=[x for k,x in z.items() if k in allow and x['mode']==mode and not P(x['out']).exists()]
        if not left:continue
        print(es,mode,len(left),flush=True)
        num=min(int(os.environ.get('EXT_WORKERS','2')) if mode=='fit' else 1,len(left))
        for i in range(num):
            pf=tmp/(cmd+es[0]+mode+str(i))
            pd.DataFrame(left[i::num]).to_csv(pf.with_suffix('.tsv'),sep='\t',index=False)
            tasks.append(subprocess.Popen(['Rscript','--vanilla','extended.R',str(pf.with_suffix('.tsv'))],stdout=pf.with_suffix('.log').open('w'),stderr=subprocess.STDOUT))
    assert [t.wait() for t in tasks]==[0]*len(tasks)
if __name__=='__main__':
    es=sys.argv[2:] or pd.read_csv('external/inputs.csv',dtype=str).study.tolist()
    action(sys.argv[1],es)
