"""Staged V60 paired trial. Only the two explicitly marked cases are technical replays."""
from pathlib import Path as P
import argparse,hashlib,sys,os,shutil,json,csv
import numpy as np,pandas as pd
parser=argparse.ArgumentParser()
parser.add_argument('action',choices=['prepare','lock','score'])
parser.add_argument('v59',type=P,help='V59 after reproduce.py prepare')
parser.add_argument('work',type=P,help='new separate working directory for this study')
parser.add_argument('id',help='numeric accession suffix')
parser.add_argument('--csv',type=P,help='directory containing counts.csv and pairs.csv')
args=parser.parse_args()
if not __debug__:raise RuntimeError('Python assertions required')
here=P(__file__).resolve().parent
w=args.work.resolve();archive=args.v59.resolve();u=P(os.getenv('PINNED_V57',archive/'upstream/V57')).resolve()
e=args.id;assert e.isdecimal() and e==str(int(e))
old=e in ('197056','268958')
os.environ['V57']=str(u)
base=u/'upstream/V55/base52'
sha=lambda f:hashlib.sha256(P(f).read_bytes()).hexdigest()
files=[]
for line in (here/'plan/frozen.sha256').read_text().splitlines():
    h,f=line.split('  ');assert sha(archive/f)==h,f
    files.append(f)
if args.action=='prepare':
    assert not w.exists(),'Choose a new working folder'
    w.mkdir(parents=True)
    for f in files:
        (w/f).parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(archive/f,w/f)
    if not old:
        assert args.csv
        d=args.csv.resolve()
        pairs=pd.read_csv(d/'pairs.csv',dtype=str,keep_default_na=False).sort_values('subject')
        assert pairs.subject.is_unique and pairs.subject.str.strip().ne('').all()
        n=len(pairs);assert n>=24
        cols=list(pairs.lesion)+list(pairs.control)
        assert len(set(cols))==2*n and all(x.strip() for x in cols)
        with (d/'counts.csv').open(encoding='utf-8-sig',newline='') as inp:
            names=next(csv.reader(inp))
            assert names[0]=='symbol' and len(names)==2*n+1 and set(names[1:])==set(cols)
        table=pd.read_csv(d/'counts.csv',keep_default_na=False,dtype={'symbol':str})
        a=table[cols].to_numpy().T
        assert a.dtype.kind in 'iu' and a.min()>=0 and a.max()<=2**31-1 and (a.sum(axis=1)>0).all()
        lab=np.asarray(table.symbol,dtype=str)
        assert len(lab)>2570 and (lab==np.char.strip(lab)).all()
        to=w/'psoriasis/inputs';to.mkdir(parents=True)
        a.astype('<i4').tofile(to/(e+'.bin'));np.save(to/(e+'.npy'),lab)
        (to/(e+'.cfg')).write_text(f'{e} 1 {n} {len(lab)} {len(lab)} 1\n')
        sys.path.insert(0,str(base/'frozen/v51'))
        os.chdir(base)
        from markers43 import markerindex
        (to/('exclude'+e+'.txt')).write_text(''.join(f'{i+1}\n' for i in markerindex(lab)[1]))
        (w/'source.json').write_text(json.dumps({f:sha(d/f) for f in ['pairs.csv','counts.csv']}))
for f in files:assert sha(w/f)==sha(archive/f)
sys.path.insert(0,str(w))
import run59 as r
assert old or (e not in r.D and e not in ['145091','145092','132195','287022','154200'])
n,d=r.n_d(e)
assert n>=24
path,mask=r.inputs(e)
rng=np.random.default_rng(580000+int(e))
order=[rng.permutation(n) for _ in range(12)]
order += [order[0][i:i+30] for i in range(30,n-29,30)]
def assignments(eid):
    assert eid==e
    for j,a in enumerate(order,1):
        assert len(set(a[:30]))==min(n,30)
        yield j,dict(aux=a[:6],A=a[6:12],B=a[12:18],full=a[6:18],guide6=a[18:24],**(dict(guide12=a[18:30]) if n>=30 else {}))
r.assignments=assignments
def check(name,b,make):
    file=w/name
    if make and not file.exists():file.write_bytes(b)
    assert file.read_bytes()==b,name
inputs=[path/(e+s) for s in ['.cfg','.bin','.npy']]+[mask,base/'payload/frozen_source.npz',base.parent/'results/parameters.csv',here/'trial.py',here/'external.py',here/'verdict.py',here/'plan/Protocol.md']
if not old:inputs.append(w/'source.json')
a=dict(study=e,n=n,design='full' if n>=30 else 'exploratory reduced',seed=580000+int(e),status='historical technical replay' if old else 'requires separate eligibility review',inputs={f.name:sha(f) for f in inputs},genes=len(r.domain(e)[0]))
check('inputs.json',(json.dumps(a,indent=2)+'\n').encode(),args.action=='prepare')
if args.action=='prepare':
    if (archive/'lib').is_dir() and not (w/'lib').exists():
        for dep in ['edgeR','limma']:
            if (archive/'lib'/dep).is_dir():shutil.copytree(archive/'lib'/dep,w/'lib'/dep)
    print(a['status'],n,a['genes'],sha('inputs.json'));sys.exit()
if args.action=='lock':
    assert not any((w/'private'/(r.key(e,x)+'.bin')).exists() for j,z in assignments(e) for k,x in z.items() if k!='aux')
    r.fit([e],['aux'],'aux')
hashes=[];lib={}
for j,z in assignments(e):
    lib[j]=r.forecast(e,z['aux'])
    for m,ps in lib[j].items():
        for k,p in ps.items():
            assert p.shape==(14,a['genes']) and np.isfinite(p).all()
            hashes.append(dict(study=e,assignment=j,m=m,model=k,sha256=hashlib.sha256(np.array(p.round(9),dtype='<f8').tobytes()).hexdigest()))
check('predictions.csv',pd.DataFrame(hashes).to_csv(index=False,lineterminator='\n').encode(),args.action=='lock')
print(len(hashes),'predictions',sha('predictions.csv'),flush=True)
if args.action=='lock':sys.exit()
r.fit([e],['A','B','full','guide6']+(['guide12'] if n>=30 else []),'tests')
scores=[];decisions=[];switch=[]
cv=pd.read_csv('plan/calibration_cv.csv').query('m==12').groupby('method')[['brier','mae']].mean()
for j,z in assignments(e):
    prob=lib[j];p=prob[12]
    ys={k:r.labels(r.SimpleNamespace(study=e,target=r.key(e,x))) for k,x in z.items()}
    for ep in ['QL','Effect','Voom']:
        val={}
        f=dict(study=e,assignment=j,endpoint=ep)
        for role,x in z.items():
            for k,y in prob[len(x)].items():
                v=val[role,k]=r.costs(y,ys[role][ep])
                scores.append(dict(**f,role=role,model=k,brier=v[0],mae=v[1]))
        for alt,ref in [('Main','Gene'),('MainCal','GeneCal'),('VoomPlus','Main')]:
            gap=lambda role:val[role,alt]-val[role,ref]
            small=(gap('A')+gap('B'))/2;large=gap('full')
            changed=(abs(small)>1e-10)&(abs(large)>1e-10)&(small*large<0)
            switch.append(dict(**f,alt=alt,ref=ref,change_B=int(changed[0]),change_A=int(changed[1])))
        for h,l in enumerate(['brier','mae']):
            pick=lambda delta: 'MainCal' if delta< -1e-10 else 'GeneCal'
            choices={'Development':pick(cv.loc['MainCal',l]-cv.loc['GeneCal',l]),'LowerRate':pick(p['MainCal'].mean()-p['GeneCal'].mean())}
            for k in ['QL','QLPlus','BlindFit','Median']:
                risk=lambda name:np.mean((p[name]-p[k])**2) if not h else np.mean(abs(p[name].mean(1)-p[k].mean(1)))
                choices['proxy'+k]=pick(risk('MainCal')-risk('GeneCal'))
            for role in ('aux','guide6','guide12'):
                if role not in z:continue
                choices[role]=pick(val[role,'MainCal'][h]-val[role,'GeneCal'][h])
                if role!='aux':
                    choices['raw'+role]=pick(val[role,'Main'][h]-val[role,'Gene'][h])
                    choices['VP'+role]='VoomPlus' if val[role,'VoomPlus'][h]<val[role,'Main'][h]-1e-10 else 'Main'
            buy=len({choices['proxy'+k] for k in ['QL','QLPlus','BlindFit']})>1
            choices['selective']=choices['guide6'] if buy else choices['proxyMedian']
            for rule,k in choices.items():
                cost=(6 if buy else 0) if rule=='selective' else 6 if rule.endswith('guide6') else 12 if rule.endswith('guide12') else 0
                decisions.append(dict(**f,rule=rule,loss=l,winner=k,value=val['full',k][h],extra=cost))
for name,x in [('scores',scores),('decisions',decisions),('switch',switch)]:r.save(x,w/(name+'.csv'))
print('Completed',e,len(scores),len(decisions),len(switch))

