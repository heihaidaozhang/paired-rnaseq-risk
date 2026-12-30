from pathlib import Path as P
import os,sys,hashlib,csv,subprocess
import numpy as np,pandas as pd
os.chdir(P(__file__).resolve().parent)
DEV='244679 283313 306437 137430 141571'.split()
OLD='197056 268958 157194 330551 193309 151243 155176 311770'.split()
ADD='249027 213761 147704 300278'.split()
TEST=OLD+ADD
D=DEV+TEST
REMOTE={'249027':'213761','213761':'249027'}
sizes=[4,6,8,10,12,16,20,24,32]
v57=P(os.getenv('V57','upstream/V57' if P('upstream/V57').is_dir() else '../Panel验证规模V57')).resolve()
def vdir(i,t):
    return v57/'upstream'/('V'+str(i)) if (v57/'upstream').exists() else P('../'+t).resolve()
v54=vdir(54,'Panel信息成本V54');v55=vdir(55,'Panel冻结验证V55')
b=v55/'base52'
p52=b if (b/'ext/244679.bin').exists() else P('../Panel独立外部验证V52').resolve()
tmp=P('private');tmp.mkdir(exist_ok=True)
def sha(file):return hashlib.sha256(P(file).read_bytes()).hexdigest()
def save(x,file):
    P(file).parent.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(x).to_csv(file,index=False,float_format='%.13g',lineterminator='\n')
def inputs(e):
    if e in DEV:return p52/'ext',b/f'exclude{e}.txt'
    if e in OLD:
        q=v54 if e in OLD[:3] else v55
        return q/'geo54/inputs',q/f'exclude{e}.txt'
    if e in ADD:return v57/'frozen_importers/inputs',v57/f'private/new/exclude{e}.txt'
    return P('psoriasis/inputs'),P('psoriasis/inputs')/f'exclude{e}.txt'
def n_d(e):return list(map(int,(inputs(e)[0]/(e+'.cfg')).read_text().split()[2:4]))
def perms(e):
    n=n_d(e)[0];rng=np.random.default_rng((570000 if e in TEST else 580000)+int(e))
    return [rng.permutation(n) for j in range(6 if e in DEV else 12)]
def seq(e):
    for j,(a,t) in enumerate(zip(perms(REMOTE.get(e,e)),perms(e)),1):
        yield j,a[:6],t if e in REMOTE else t[6:]
def jobs(es):
    out={}
    def add(e,idx,ds=False):
        mode='ds' if ds else 'fit'
        ids=','.join(str(int(i)+1) for i in idx)
        key=hashlib.sha256((e+'_'+mode+'_'+ids).encode()).hexdigest()[:24]
        path,mask=inputs(e)
        out[key]=dict(study=e,mode=mode,path=path.as_posix(),mask=mask.as_posix(),ids=ids,out='private/'+key+'.bin')
        return key
    roles=[]
    for e in es:
        for j,a,t in seq(e):
            u=REMOTE.get(e,e)
            def rec(name,indices,aux=a):
                roles.append(dict(study=e,assignment=j,role=name,m=len(indices),auxiliary=u,aux=add(u,aux),target=add(e,indices) if not(e in TEST and name in ('A','B','full')) else 'V57',ds=add(u,aux,True) if j<=(3 if e in DEV else 1) and not name.startswith('swap') else '-'))
            if e not in DEV:
                rec('A',t[:6]);rec('B',t[6:12]);rec('full',t[:12])
            if e in DEV or j<=3:
                for m in sizes:
                    if m<=len(t) and (e in DEV or m not in [6,12]):rec('curve',t[:m])
            if j==1 and e in (OLD[:2] if e in TEST else []):
                for i in range(18):
                    z=np.r_[a,t[:12]];z[i]=t[12]
                    for s,l,h in [('A',6,12),('B',12,18),('full',6,18)]:
                        if i<6 or l<=i<h:
                            if i<6:
                                roles.append(dict(study=e,assignment=j,role='swap'+str(i)+s,m=h-l,auxiliary=e,aux=add(e,z[:6]),target='V57',ds='-'))
                            else:rec('swap'+str(i)+s,z[l:h])
    return roles,out
def plan(es=D):
    a,z=jobs(es)
    return a,[dict(study=e,N=n_d(e)[0],**{k:sha(inputs(e)[0]/(e+'.'+k)) for k in ['bin','cfg']},mask=sha(inputs(e)[1])) for e in es],z
def run(es=D,record='plan',action='fit'):
    a,info,z=plan(es)
    if action=='record':
        save(a,record+'/roles.csv');save(info,record+'/inputs.csv')
        print(len(z),len(a));return
    for n,v in [('roles',a),('inputs',info)]:
        f=tmp/(record.split('/')[-1]+n+'.csv');save(v,f);assert sha(f)==sha(record+'/'+n+'.csv'),f
    workers=int(os.getenv('WORKERS','4'))
    what=os.getenv('MODE','both')
    tasks=[]
    for mode in ['fit','ds']:
        if what not in [mode,'both']:continue
        left=[row for k,row in z.items() if row['mode']==mode and not P(row['out']).exists()]
        if not left:continue
        print(mode,len(left),flush=True)
        count=min(workers if mode=='fit' else 1,len(left))
        for i in range(count):
            prefix=tmp/(record.split('/')[-1]+mode+str(i))
            pd.DataFrame(left[i::count]).to_csv(prefix.with_suffix('.tsv'),sep='\t',index=False)
            tasks.append(subprocess.Popen(['Rscript','--vanilla','runfit.R',str(prefix.with_suffix('.tsv'))],stdout=prefix.with_suffix('.log').open('w'),stderr=subprocess.STDOUT))
    assert [t.wait() for t in tasks]==[0]*len(tasks)
if __name__=='__main__':run(action=sys.argv[1])
