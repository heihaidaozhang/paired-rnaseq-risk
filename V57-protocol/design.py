"""Construct all V57 prediction records before fitting outcome panels."""
import sys,os,shutil,hashlib,subprocess
from pathlib import Path as P
import numpy as np,pandas as pd
root=P(__file__).parent.resolve()
os.chdir(root)
v54=P(os.getenv('V54','../Panel信息成本V54')).resolve()
v55=P(os.getenv('V55','../Panel冻结验证V55')).resolve()
v56=P(os.getenv('V56','../Panel冻结验证V56')).resolve()
sys.path.insert(0,str(v55/'code'))
os.chdir(v55)
import model as m
from study import params
from project import project
coefs=params()
os.chdir(root)
sys.path.insert(0,str(v56))
from decision import slab,envelope
from analysis56 import rankmetrics
studies=['197056','268958','157194','330551','193309','151243','155176','311770']
ps=['197056','268958']
def source(e):return v54 if e in studies[:3] else v55
def inp(e):return source(e)/'geo54/inputs'
def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def save(v,k):
    P(k).parent.mkdir(exist_ok=True,parents=True)
    pd.DataFrame(v).to_csv(k,index=False,float_format='%.13g',lineterminator='\n')
def sequence(e,n):
    rng=np.random.default_rng(570000+int(e))
    rows=[rng.permutation(n) for _ in range(12)]
    return [x[:18] for x in rows]+[rows[0][18*i:18*(i+1)] for i in range(1,min(3,n//18))]
def predict(e):
    def layout(k,n):
        rows=sequence(e,n)
        assert len(set(np.concatenate([rows[0]]+rows[12:])))==(len(rows)-11)*18
        return [(z[6:],z[:6]) for z in (rows+[rows[0]]*(24-len(rows)))]
    m.layout=layout
    x=m.prepare(e,'P' if e in ps else 'A',str(inp(e)))
    rows=sequence(e,x['n'])
    a=m.predict(x,*coefs)
    w=pd.read_csv(v55/'plan/weights.csv')
    a['Stack']=sum(b*a[k] for k,b in zip(w.method,w.weight) if b>0)
    r=np.median([a[k].mean(-1) for k in ['Source','Marker','Gene','Coherence','Bit2']],0)
    a['Projected']=project(a['Main'],r)
    out={k:a[k][:len(rows)] for k in ['Gene','Main','Stack','Ensemble','Projected']}
    bounds=[envelope(len(x['si']),z.mean(),.209) for z in a['Coherence'][:len(rows)]]
    out['SafeGene']=np.array([slab(p,*b) for p,b in zip(out['Gene'],bounds)])
    return x,rows,out,bounds
def record(es,folder):
    folder=P(folder);folder.mkdir(exist_ok=True,parents=True);hashes=[];inputs=[];sets=[]
    for e in es:
        x,rows,p,bounds=predict(e)
        print('Forecasts',e,len(rows),len(x['si']),flush=True)
        for i,u in enumerate(rows):
            sets.append(dict(study=e,assignment=i+1,disjoint=int(i==0 or i>=12),cohort=x['n'],genes=len(x['si']),lo=bounds[i][0],hi=bounds[i][1],roles=m.digest(u.astype('<i4'))))
            for name,q in p.items():hashes.append(dict(study=e,assignment=i+1,method=name,digest=m.digest(q[i].round(10).astype('<f8'))))
        for k in [*(inp(e)/(e+'.'+s) for s in ['bin','cfg','npy']),source(e)/('exclude'+e+'.txt')]:
            inputs.append(dict(study=e,file=k.name,digest=sha(k)))
    for f in [v55/'results/parameters.csv',v55/'plan/weights.csv',v55/'base52/payload/frozen_source.npz',v55/'code/model.py',v55/'code/project.py',v56/'decision.py',v56/'analysis56.py']:
        inputs.append(dict(study='archive',file=f.name,digest=sha(f)))
    save(hashes,folder/'predictions.csv');save(sets,folder/'assignments.csv');save(inputs,folder/'inputs.csv')
def run(es=studies,folder='plan',base=P('private')):
    if not __debug__:raise RuntimeError('Assertions are required')
    if sys.argv[1]=='record':record(es,folder)
    elif sys.argv[1]=='fit':
        workers=int(os.getenv('WORKERS','3'))
        record(es,base/'verify')
        for p in P(folder).glob('*.csv'):assert sha(p)==sha(base/'verify'/p.name),p
        for i in range(0,len(es),workers):
            codes=es[i:i+workers]
            print('Paired fits',codes,flush=True)
            for e in codes:
                n=int((inp(e)/(e+'.cfg')).read_text().split()[2])
                np.savetxt(base/(e+'.txt'),np.asarray(sequence(e,n))+1,fmt='%d')
            tasks=[subprocess.Popen(['Rscript','--vanilla','fit.R',str(base),str(inp(e)),str(source(e)),e],stdout=(base/(e+'.log')).open('w'),stderr=subprocess.STDOUT) for e in codes]
            rc=[t.wait() for t in tasks]
            if any(rc):raise RuntimeError((codes,rc))
if __name__=='__main__':run()
