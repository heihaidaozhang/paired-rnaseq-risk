"""Independent audit from the public release tables. Standard library only.
Use --input PATH_PARENT_OF_V58_AND_V59 --out PATH_TO_TABLES_TO_CHECK
Both paths are read-only. The two partition components require fitted arrays
for independent identification. Here we check their sum and feasible bounds.
"""
import argparse
import csv
from decimal import Decimal as D, getcontext
from pathlib import Path
getcontext().prec=36
EPS=D('1e-10')
TOL=D('5e-11')
MEASURES=('observed','forecast','brier','mae')
CONTROL=('Main','MainCal','QLPlus')
PR='VoomPlus'
J=range(1,13)


def rows(path):
    with path.open(encoding='utf-8-sig',newline='') as fp:
        yield from csv.DictReader(fp)


def av(xs):
    a=list(xs)
    return sum(a,D(0))/len(a)


def audit(root,out):
    if not __debug__:raise RuntimeError('Assertions required')
    raw={}
    second={'132195','145091','145092','197056','268958','287022'}
    overlap=0
    for fn,earlier in [('V59/expected/residual_scores.csv',False),('V59/expected/scores.csv',False),
                       ('V58/expected/results/scores.csv',True)]:
        for q in rows(root/fn):
            if q['role']!='full' or q['model'] not in (*CONTROL,PR):continue
            if q.get('source','local')!='local':continue
            ep=q['endpoint']
            if earlier and ep!='QL':continue
            j=int(q['assignment'])
            if j not in J:continue
            s=q.get('study','132195')
            key=(s,ep,q['model'],j)
            v={k:D(q[k]) for k in MEASURES}
            assert all(D(0)<=z<=D(1) for z in v.values()),key
            if key in raw:
                assert earlier and s in ('197056','268958')
                assert all(abs(raw[key][k]-v[k])<=TOL for k in MEASURES)
                overlap+=1
                continue
            raw[key]=v
    assert overlap==96
    cohort={k[0] for k in raw}
    cells={(s,e) for s,e,m,j in raw}
    assert len(cohort)==16 and len(raw)==28*4*12 and len(cells)==28
    for s in cohort:
        assert {e for i,e in cells if i==s}==({'QL','Voom','Effect'} if s in second else {'QL'})
    worst=D(0)
    def match(name,key,values):
        nonlocal worst
        seen=set()
        for r in rows(out/(name+'.csv')):
            ix=tuple(r[k] for k in key)
            assert ix in values and ix not in seen,(name,ix)
            seen.add(ix)
            for k,v in values[ix].items():
                diff=abs(D(r[k])-v)
                assert diff<TOL,(name,ix,k,r[k],v)
                worst=max(worst,diff)
            if name=='partition':
                b,u,h,w,k,t=map(D,(r[j] for j in ['brier','mae','bias','observed','centered','rate_squared']))
                assert abs(k+t-b)<TOL and min(k,t)>=0,(ix,k,t,b)
                assert abs(h)<=u+TOL and u*u<=t+TOL and t<=u+TOL,(ix,h,u,t)
                assert 0<=w<=1
        assert seen==set(values),(name,seen.symmetric_difference(values))
        print(name,'verified',len(seen),'rows')

    means={}
    dif={}
    joint={}
    part={}
    for s,e in sorted(cells):
        for m in (*CONTROL,PR):
            mean={k:av(raw[s,e,m,j][k] for j in J) for k in MEASURES}
            means[s,e,m]=mean
            if s in second and e=='QL':
                part[s,m]=dict(brier=mean['brier'],mae=mean['mae'],observed=mean['observed'],
                               bias=mean['forecast']-mean['observed'])
        z=means[s,e,PR]
        common=set(J)
        for m in CONTROL:
            u=means[s,e,m]
            gb=u['brier']-z['brier']
            ga=u['mae']-z['mae']
            def wins(measure):
                return {j for j in J if raw[s,e,m,j][measure]>raw[s,e,PR,j][measure]+EPS}
            b,a=wins('brier'),wins('mae')
            common&=a&b
            dif[s,e,m]=dict(brier=gb,rate=ga,wins_B=len(b),wins_A=len(a),joint=len(a&b),first=int(1 in a&b),
                            positive_both=int(gb>EPS and ga>EPS))
        all3=all(dif[s,e,m]['positive_both'] for m in CONTROL)
        joint[s,e]=dict(voom_brier=z['brier'],voom_rate=z['mae'],beats_three=int(all3),all_wins=len(common),
                        first=int(1 in common),nine_and_first=int(all3 and 1 in common and len(common)>=9))
    match('means',['study','endpoint','model'],means)
    match('contrasts',['study','endpoint','comparator'],dif)
    match('joint',['study','endpoint'],joint)
    match('partition',['study','model'],part)
    members={s:[s] for s in cohort}
    for leader,other in [('145091','145092'),('213761','249027')]:
        members[leader]+=members.pop(other)
    skin={'145091','132195','197056','268958'}
    groups={'Skin':skin,'Other':set(members)-skin-{'287022'},'All':set(members),
            'Skin_without_treated_study':skin-{'132195'}}
    table={}
    for m in CONTROL:
        score={}
        for s,ss in members.items():
            score[s]=[av(raw[i,'QL',m,j][k]-raw[i,'QL',PR,j][k] for i in ss for j in J)
                      for k in ('brier','mae')]
        for group,keys in groups.items():
            for omit in keys|{'0'}:
                z=[score[s] for s in keys-{omit}]
                b,a=zip(*z)
                table[group,m,omit]=dict(n=len(z),brier=av(b),rate=av(a),positive_B=sum(i>EPS for i in b),
                    positive_A=sum(i>EPS for i in a),joint=sum(min(i,j)>EPS for i,j in z))
    match('cluster',['group','comparator','omit'],table)
    print('Read',len(raw),'unique archived model scores. Maximum absolute discrepancy',worst)
    print('Partition components checked for sum and feasibility only.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',type=Path,required=True)
    parser.add_argument('--out',type=Path,required=True)
    arg=parser.parse_args()
    audit(arg.input,arg.out)
