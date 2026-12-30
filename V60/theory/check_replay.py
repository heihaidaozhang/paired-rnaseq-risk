"""Separate audit of a V60 technical replay using exported losses.
Usage: python -B theory/check_replay.py checks/t197056

The audit accepts just scores.csv, decisions.csv and switch.csv. It also
uses the local calibration_cv.csv if available. It cannot reconstruct the
underlying gene-level fits or proxy arrays from aggregate losses alone.
"""
import argparse
from csv import DictReader
from decimal import Decimal as D
from itertools import product
from pathlib import Path

EPS=D('1e-10')
TOL=D('5e-12')
STUDIES={'197056','268958'}
EP=('QL','Voom','Effect')
LOSS=('brier','mae')
DRAW=tuple(map(str,range(1,13)))
ROLES=('A','B','full','aux','guide6','guide12')
MODELS=('Gene','Main','GeneCal','MainCal','VoomPlus','QLPlus','QL','Median','History','BlindFit','Equal')
RULES=('Development','LowerRate','proxyQL','proxyQLPlus','proxyBlindFit','proxyMedian',
       'aux','guide6','guide12','rawguide6','rawguide12','VPguide6','VPguide12','selective')
BINARY={'MainCal','GeneCal'}
PAIRS=(('MainCal','GeneCal'),('Main','Gene'),('VoomPlus','Main'))


def read(path):
    with path.open(encoding='utf-8-sig',newline='') as f:
        yield from DictReader(f)


def verify(root):
    if not __debug__:raise RuntimeError('Assertions required')
    studies=set()
    def index(name,cols,expected):
        tab={}
        for row in read(root/(name+'.csv')):
            studies.add(row['study'])
            key=tuple(row[k] for k in cols)
            assert key not in tab,(name,'duplicate',key)
            tab[key]=row
        assert set(tab)==set(expected),(name,'unexpected or missing keys')
        return tab

    scores=index('scores',['assignment','endpoint','role','model'],product(DRAW,EP,ROLES,MODELS))
    choices=index('decisions',['assignment','endpoint','loss','rule'],product(DRAW,EP,LOSS,RULES))
    signs=index('switch',['assignment','endpoint','alt','ref'],
                ((j,e,a,b) for j,e in product(DRAW,EP) for a,b in PAIRS))
    assert len(studies)==1 and studies<=STUDIES,studies
    for row in scores.values():
        for loss in LOSS:assert 0<=D(row[loss])<=1,row

    cv=root/'plan/calibration_cv.csv'
    default={}
    if cv.is_file():
        rec=[q for q in read(cv) if q['m']=='12']
        for l in LOSS:
            cells={m:{q['hold']:D(q[l]) for q in rec if q['method']==m} for m in BINARY}
            assert len(cells['MainCal'])==5 and cells['MainCal'].keys()==cells['GeneCal'].keys()
            default[l]=('MainCal' if sum(cells['MainCal'].values())+5*EPS<sum(cells['GeneCal'].values())
                        else 'GeneCal')
    else:
        for l in LOSS:default[l]=choices['1','QL',l,'Development']['winner']

    for j,e,l in product(DRAW,EP,LOSS):
        def win(rule):
            return choices[j,e,l,rule]['winner']
        def score(m,role):
            return D(scores[j,e,role,m][l])
        for alt,ref in PAIRS:
            halves=sum(score(alt,i)-score(ref,i) for i in ['A','B'])/2
            full=score(alt,'full')-score(ref,'full')
            changed=min(halves,full)<-EPS and max(halves,full)>EPS
            key='change_B' if l=='brier' else 'change_A'
            assert int(signs[j,e,alt,ref][key])==int(changed),(j,e,l,alt,'reversal')

        assert win('Development')==default[l]
        assert win('LowerRate')==choices[j,'QL','mae','LowerRate']['winner']
        for method in ('proxyQL','proxyQLPlus','proxyBlindFit','proxyMedian'):
            assert win(method)==choices[j,'QL',l,method]['winner'],(j,e,l,method)
        buy=len({win(r) for r in ('proxyQL','proxyQLPlus','proxyBlindFit')})>1
        assert win('selective')==win('guide6' if buy else 'proxyMedian')
        charges={'selective':6 if buy else 0}
        for role,n in [('aux',0),('guide6',6),('guide12',12)]:
            for prefix,(alt,ref) in zip(('','raw','VP'),PAIRS):
                if n==0 and prefix:continue
                rule=prefix+role
                charges[rule]=n
                selected=alt if score(alt,role)+EPS<score(ref,role) else ref
                if prefix=='raw':selected+='Cal'
                assert win(rule)==selected,(j,e,l,rule,selected)
        for rule in RULES:
            q=choices[j,e,l,rule]
            assert q['winner'] in ({'VoomPlus','Main'} if rule.startswith('VP') else BINARY),q
            assert int(q['extra'])==charges.get(rule,0),q
            assert abs(D(q['value'])-score(q['winner'],'full'))<TOL,q

    print('Verified replay',next(iter(studies)),len(scores),'score rows,',len(choices),
          'target choices and charges,',len(signs),'reversal rows.')
    print('Development source:', 'calibration table' if cv.is_file() else 'consistency only')
    print('Proxy and lower-rate choices checked for cross-endpoint consistency, without gene-level reconstruction.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('study_dir',type=Path)
    verify(parser.parse_args().study_dir)
