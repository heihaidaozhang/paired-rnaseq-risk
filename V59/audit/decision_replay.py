"""Compare the archived decisions with a standalone implementation of Protocol.md.
Only aggregate CSVs. No import of the modelling code. No statement of outcome independence.
"""
import csv, json
from pathlib import Path
from statistics import mean
from itertools import product
HERE = Path(__file__).resolve().parent
import sys
BASE = HERE.parent
arm=sys.argv[1] if len(sys.argv)>1 else 'results'
def read(name):
    name=name.replace('results/',arm+'/').replace('./checks/math_audit/proxy_definition.csv',arm+'/proxy_definition.csv')
    with (BASE/name).open(encoding="utf-8-sig",newline="") as fp:
        return list(csv.DictReader(fp))
def identifier(r):
    return (r['study'], int(r['assignment']),r['endpoint'])
stats=read('results/scores.csv')
s={(identifier(r),r['role'],r['model']):r for r in stats}
proxies={(r['study'],int(r['assignment']),r['rule'],r['loss']):r for r in read('results/proxies.csv')}
dev=read("plan/calibration_cv.csv")
actions=read('results/choices.csv')
a={(identifier(r),r['loss'],r['rule']):r for r in actions}
assert len(a)==len(actions)==61*3*14*2 and len(s)==len(stats)==61*3*6*11
flips=read('results/stability.csv')
f={(identifier(r),r['model']):r for r in flips}
assert len(f)==len(flips)==61*3*2
ref=read('./checks/math_audit/proxy_definition.csv')
for r in ref:
    q=proxies[r['study'],int(r['assignment']),'Proxy'+r['proxy'],'mae']
    for src,dest in [('planned_margin','gap'),('locked_margin','oldgap')]:
        assert abs(float(r[src])-float(q[dest]))<1.e-10
tol=1.e-10
def sign(x):
    return int(x>tol)-int(x< -tol)
def choice(scores):
    return int(scores[1]<scores[0]-tol)
def difference(x):
    return x[1]-x[0]
metrics=['brier','mae']
models=['GeneCal','MainCal']
raw=['Gene','Main']
def readscore(idx,role,metric,methods=models):
    return [float(s[idx,role,k][metric]) for k in methods]
for e in ['197056','268958','145092','287022','145091']:
    for j,endpoint in product(range(1,14 if e=='145091' else 13),['QL','Voom','Effect']):
        i=(e,j,endpoint)
        for metric in metrics:
            cv=[mean(float(r[metric]) for r in dev if r['method']==k and r['m']=='12') for k in models]
            decisions={'Development':choice(cv),'AlwaysMain':1,'AlwaysGene':0,
                       'LowerRate':choice(readscore(i,'full','forecast'))}
            for k in ['ProxyMedian','ProxyBlindFit','ProxyQL','ProxyQLPlus']:
                decisions[k]=int(proxies[e,j,k,metric]['protocol'])
            disagreement=len({decisions[k] for k in ['ProxyBlindFit','ProxyQL','ProxyQLPlus']})>1
            for role in ['guide6','guide12','aux']:
                decisions[role]=choice(readscore(i,role,metric))
                if role!='aux':
                    decisions[role+'Raw']=choice(readscore(i,role,metric,raw))
            decisions['Selective']=decisions['guide6' if disagreement else 'ProxyMedian']
            target=readscore(i,'full',metric)
            for k,b in decisions.items():
                cost=12 if k.startswith('guide12') else 6 if k.startswith('guide6') or (k=='Selective' and disagreement) else 0
                r=a[i,metric,k]
                assert int(r['main'])==b and int(r['extra'])==cost
                assert abs(float(r['margin'])-difference(target))<tol
                assert abs(float(r['value'])-target[b])<tol
                assert abs(float(r['regret'])-(target[b]-min(target)))<tol
                assert int(r['wrong'])==int(target[b]-min(target)>tol)
        for methods in (models,raw):
            r=f[i,methods[1]]
            ss=[]
            for metric,key in zip(metrics,['B','A']):
                h=mean(difference(readscore(i,name,metric,methods)) for name in ('A','B'))
                z=difference(readscore(i,'full',metric,methods))
                assert abs(float(r['d'+key.lower()+'6'])-h)<tol
                assert abs(float(r['d'+key.lower()+'12'])-z)<tol
                assert int(r[key])==int(sign(h)*sign(z)==-1)
                ss.append((sign(h),sign(z)))
            assert int(r['forward'])==int(ss==[(1,-1),(1,-1)])
            assert int(r['reverse'])==int(ss==[(-1,1),(-1,1)])
            assert int(r['both'])==int(all(x*y<0 for x,y in ss))
            assert int(r['either'])==int(any(x*y<0 for x,y in ss))
out={}
for jset,group in [('twelve',range(1,13)),('first',[1]),('second_block',[13])]:
    d={}
    for metric,k in product(metrics,['ProxyMedian','Development']):
        gain=[float(a[('145091',j,'QL'),metric,k]['value'])-float(a[('145091',j,'QL'),metric,'guide6']['value']) for j in group]
        d[metric+'_'+k]=mean(gain)
    out[jset]=dict(gains=d,passes=all(v>tol for v in d.values()))
out.update(decisions=len(a),stability=len(f),scores=len(s),proxy_rate_checks=len(ref))
print(json.dumps(out,indent=2))
if arm=='results':(BASE/'private/decision_replay.json').write_text(json.dumps(out,indent=2)+'\n',encoding='utf8',newline='\n')

