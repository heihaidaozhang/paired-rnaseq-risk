"""Independent checks of paired size perturbation after nested.py and complement.py.

Rebuild roles, predictions and signed replication labels via the audit implementation.
No import from the scoring or perturbation pipelines. No individual records emitted.
Run from the V56 root with V55 set, or with the completed upstream/ directory.
"""
from collections import defaultdict
from statistics import mean
import hashlib
import json
import numpy as np
from recompute import ROOT, HERE, EPS, TASKS, layout, get, labels, rows, base_models, compare


def indexed(name, columns, expected):
    records=rows(ROOT/'results'/(name+'.csv'))
    values={tuple(r[c] for c in columns.split()):r for r in records}
    assert len(values)==len(records)==expected,name
    return values


def jobs(folder,e):
    path=folder/'ext'/f'validation{e}.txt'
    records=[line.split() for line in path.read_text().splitlines()]
    assignments={r[0]:np.array([int(x)-1 for x in r[1:]]) for r in records}
    assert len(records)==len(assignments)
    if folder!=ROOT:
        assert len(records)==24
        for f in [f'exclude{e}.txt',f'ext/{e}.bin',f'ext/{e}.cfg']:
            assert hashlib.sha256((folder/f).read_bytes()).digest()==hashlib.sha256((ROOT/f).read_bytes()).digest()
    return assignments


def risk(p,y):
    # E(score^2) - 2 E(score*label) + E(label^2), with one common label vector.
    frac=np.count_nonzero(y)/len(y)
    rates=p.sum(axis=1)/len(y)
    brier=(np.square(p).sum()-2*p[:,y].sum())/p.size+frac
    mae=mean(abs(v-frac) for v in rates)
    meansq=mean((v-frac)**2 for v in rates)
    residual=np.square((p-rates[:,None])-(y.astype(float)-frac)).mean()
    assert abs(brier-meansq-residual)<1e-12
    return dict(rate=frac,forecast=mean(rates),mae=mae,brier=brier,meanpart=meansq)


def paired_change(scores,arm,method):
    x=scores[arm,method]
    g=scores[arm,'Gene']
    return np.array([x[k]-g[k] for k in ('brier','mae')])


def verify():
    tables={
        'halves':indexed('halves','study draw half method',1080),
        'parts':indexed('parts','study draw half',144),
        'nested':indexed('nested','study draw size method',720),
        'nested_summary':indexed('nested_summary','study size method',30),
        'reversals':indexed('reversals','study draw comparison',288)}
    report={'rows':{k:len(x) for k,x in tables.items()},'studies':{}}
    errors=defaultdict(dict)
    max_identity=0.
    groups=defaultdict(list)
    for design,e,a in TASKS:
        if design=='local6':
            continue
        loc,ti,ai,markers,training,tests=layout(design,e,a)
        original=ROOT if design=='remote' else ROOT/'scratch/nested'
        first='local6' if design=='remote' else 'half'
        second=ROOT/'scratch/complement'
        paths=[(original,first),(second,'other'),(ROOT,design)]
        schedules=[jobs(path,e) for path,_ in paths]
        if design=='remote':
            own=layout('local6',e,e)
            assert np.array_equal(own[0],loc) and np.array_equal(own[1],ti)
        details=defaultdict(lambda:defaultdict(int))
        by_draw=[]
        for j,test in enumerate(tests):
            key=(e,str(j+1))
            positions=[sched[k+str(j)+'Y'] for sched,(_,k) in zip(schedules,paths)]
            v,w,full=positions
            assert len(v)==len(w)==6 and len(full)==12
            assert np.array_equal(full,test)
            assert set(v).isdisjoint(w) and set(v)|set(w)==set(full)
            assert np.array_equal(v,full[6:] if design=='remote' else full[:6])
            assert np.array_equal(w,full[:6] if design=='remote' else full[6:])
            assert a!=e or set(training[j]).isdisjoint(full)
            pred=base_models(e,a,training[j],loc,ai,markers)
            # Use remote auxiliary forecasts even in the remote six-patient subset.
            outcome={}
            records={}
            for name,(path,k),patients in zip(('initial','other','full'),paths,positions):
                cell=path/'fit'/f'validation{e}_{k}{j}Y_q.ok'
                assert cell.read_text().split()[:2]==[e,k+str(j)+'Y']
                y=labels(e,j,k,ti,loc,len(patients),(path,get(e)[1].shape[2]))
                outcome[name]=y
                for method in ('Gene','Main','Projected','Ensemble','Stack'):
                    values=risk(pred[method],y)
                    records[name,method]=values
                    short={c:z for c,z in values.items() if c!='meanpart'}
                    compare(tables['halves'].pop(key+(name,method)),short,errors['halves'])
                    if name!='other':
                        item=values.copy()
                        item['mean']=item.pop('forecast')
                        gid=(e,str(len(patients)),method)
                        groups[gid].append(dict(draw=j+1,**item))
                        compare(tables['nested'].pop(key+gid[1:]),item,errors['nested'])
            y12=outcome['full']
            bdiff=paired_change(records,'full','Main')[0]
            shifts=[]
            for h,half in enumerate(['initial','other']):
                y6=outcome[half]
                added=np.count_nonzero(y12 & ~y6)
                removed=np.count_nonzero(y6 & ~y12)
                chg=bdiff-paired_change(records,half,'Main')[0]
                # Build the two components without subtracting them from the total.
                # The rate contribution is the double difference of squared mean errors.
                def mean_gap(arm):
                    return records[arm,'Main']['meanpart']-records[arm,'Gene']['meanpart']
                rate_term=mean_gap('full')-mean_gap(half)
                change=y12.astype(float)-y6.astype(float)
                assert int(change.sum())==added-removed
                centered=change-change.mean()
                alignment=-2*(np.mean(pred['Main']*centered)-np.mean(pred['Gene']*centered))
                error=abs(chg-rate_term-alignment)
                max_identity=max(max_identity,error)
                assert error<1e-12
                part=dict(added=added,removed=removed,change=chg,rate_term=rate_term,alignment=alignment)
                compare(tables['parts'].pop(key+(str(h),)),part,errors['parts'])
                shifts.append(chg)
            for method in ('Main','Projected','Ensemble','Stack'):
                initial,other,twelve=[paired_change(records,z,method) for z in ('initial','other','full')]
                six=.5*(initial+other)
                loses=lambda arr: bool(np.all(arr>EPS))
                wins=lambda arr: bool(np.all(arr<-EPS))
                reverse=loses(six) and wins(twelve)
                result=dict(db6=six[0],da6=six[1],db12=twelve[0],da12=twelve[1],reverse=int(reverse))
                compare(tables['reversals'].pop(key+(method,)),result,errors['reversals'])
                if method=='Main':
                    assert abs(mean(shifts)-(twelve[0]-six[0]))<1e-12
                d=details[method]
                d['pooled_halves_to_full']+=int(reverse)
                d['initial_to_full']+=int(loses(initial) and wins(twelve))
                d['other_to_full']+=int(loses(other) and wins(twelve))
                d['both_halves_separately_to_full']+=int(loses(initial) and loses(other) and wins(twelve))
                d['opposite_direction_pooled']+=int(wins(six) and loses(twelve))
                if j==0:
                    d['first_pooled_reversal']=int(reverse)
                    d['first_both_individually']=int(loses(initial) and loses(other) and wins(twelve))
            by_draw.append(tuple(int(y.sum()) for y in outcome.values()))
        report['studies'][e]=dict(auxiliary_series=a,observed_first_initial_other_full=by_draw[0],
                                   n_gene=len(loc),draws=len(by_draw),reversal_counts=details)
    for key,observed in groups.items():
        compare(tables['nested_summary'].pop(key),{k:mean(x[k] for x in observed) for k in observed[0]},errors['nested_summary'])
    assert all(not r for r in tables.values())
    report.update(max_identity_error=max_identity,max_absolute_errors=errors)
    (HERE/'nested.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print('PASS nested and complementary half panels',report['rows'],max_identity)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    verify()
