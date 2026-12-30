"""Independent check of every finite table entry with exact integer comparisons.

    python code/independent.py data results

The archival CSV decimals determine the signs. No model refit, group resampling,
optimisation routine or floating-point threshold is used. The paired counters are
conditional on the stored outcomes. They do not count new patient panels.
"""
import csv
from decimal import Decimal
from fractions import Fraction
from pathlib import Path
import sys

import numpy as np

UNIT = 10**15
TOL = UNIT // 10**10
COMPARATORS = ('Main', 'MainCal', 'QLPlus')
ENDPOINTS = ('QL', 'Effect', 'Voom')
ARMS = {'145091':'PSORT-D', '145092':'PSORT-R', '197056':'ARROW',
        '268958':'ESPRIT', '132195':'GSE132195'}
STUDIES = ('PSORT', 'ARROW', 'ESPRIT', 'GSE132195')


def rows(file):
    with file.open(encoding='utf-8-sig', newline='') as stream:
        yield from csv.DictReader(stream)


def scale(value):
    x = Fraction(Decimal(value)) * UNIT
    if x.denominator != 1 or not 0 <= x <= UNIT:
        raise ValueError('Unexpected precision or invalid loss in source table')
    return x.numerator


def read_scores(root):
    scores = {}
    for filename in ('scores.csv', 'residual_scores.csv'):
        for row in rows(root / filename):
            if row['role'] != 'full' or int(row['assignment']) > 12:
                continue
            study = row.get('study', '132195')
            if study not in ARMS or row.get('source', 'local') != 'local':
                continue
            if row['model'] not in COMPARATORS + ('VoomPlus',):
                continue
            key = (row['endpoint'], ARMS[study], row['model'], int(row['assignment']))
            assert key not in scores
            scores[key] = scale(row['brier']), scale(row['mae'])
    assert len(scores) == 3*5*4*12
    return scores


def contrasts(scores, endpoint):
    # Six contrasts per allocation ordered by comparator and then by loss.
    result = {}
    for arm in ARMS.values():
        g = []
        for j in range(1, 13):
            vp = scores[endpoint,arm,'VoomPlus',j]
            g.append([scores[endpoint,arm,c,j][l]-vp[l]
                      for c in COMPARATORS for l in (0,1)])
        result[arm] = np.array(g, dtype=np.int64)
    return result


def varcov(a, b):
    # Population covariance under an exact uniform marginal over assignments.
    n = len(a)
    a = list(map(int,a))
    b = list(map(int,b))
    return Fraction(n * sum(x*y for x,y in zip(a,b)) - sum(a)*sum(b), (n*UNIT)**2)


def verify_variance(g, endpoint, expected):
    for i,c in enumerate(COMPARATORS):
        parts = {}
        for arm in g:
            b, a = g[arm][:,2*i:2*i+2].T
            weight = Fraction(1,8 if arm.startswith('PSORT-') else 4)
            parts[arm] = [weight**2 * varcov(x,y) for x,y in ((b,b),(a,a),(b,a))]
        parts['Total'] = list(map(sum,zip(*parts.values())))
        parts['PSORT'] = [x+y for x,y in zip(parts['PSORT-D'],parts['PSORT-R'])]
        for label,vals in parts.items():
            record = expected.pop((endpoint,c,label))
            for key, val in zip(('var_B','var_A','cov_BA'),vals):
                assert abs(float(val) - float(record[key])) < 1e-14


def audit(data, results):
    scores = read_scores(data)
    target = {(r['endpoint'],r['omit'],Fraction(r['rho']),r['comparator']): r
              for r in rows(results/'allocations.csv')}
    variance = {(r['endpoint'],r['comparator'],r['component']): r
                for r in rows(results/'variance.csv')}
    assert len(target) == 240 and len(variance) == 63
    for endpoint in ENDPOINTS:
        g = contrasts(scores,endpoint)
        verify_variance(g,endpoint,variance)
        # Values expressed in units of 1/(2*UNIT) avoid truncation when
        # averaging PSORT arms. The other three studies remain separate.
        pair = (g['PSORT-D'][:,None,:]+g['PSORT-R'][None,:,:]).reshape(144,6)
        panels = {'PSORT':pair, **{s:2*g[s] for s in STUDIES[1:]}}
        for omit in ('none',)+STUDIES:
            keep = [v for k,v in panels.items() if k != omit]
            n = len(keep)
            # Each extreme move takes k/40 from one study to another.
            # k<=4, n<=4. Even the conservative absolute numerator bound
            # (40*n*2+4*n*4)*UNIT fits comfortably in a signed int64.
            assert (40*n*2+4*n*4)*UNIT < 2**63
            shape = [len(a) for a in keep]
            grids = [a.reshape((1,)*i+(len(a),)+(1,)*(n-i-1)+(6,))
                     for i,a in enumerate(keep)]
            centre = 40 * sum(grids)
            loss = np.zeros_like(centre)
            for source in grids:
                for dest in grids:
                    np.maximum(loss,source-dest,out=loss)
            for k in (0,1,2,4):
                numer = (centre - n*k*loss).reshape(-1,3,2)
                denom = 2*40*n*UNIT
                assert len(numer) == int(np.prod(shape))
                above = numer > 2*40*n*TOL
                if endpoint=='QL' and omit=='none' and k==0:
                    print('Six strict gain counts (Brier, rate) in',len(numer),
                          'tuples:',dict(zip(COMPARATORS,above.sum(axis=0).tolist())))
                    print('All six:',int(above.all(axis=(1,2)).sum()))
                for pos,c in enumerate(COMPARATORS+('All',)):
                    rec = target.pop((endpoint,omit,Fraction(k,40),c))
                    gains = numer[:,pos] if pos<3 else numer.min(axis=1)
                    hit = above[:,pos] if pos<3 else above.all(axis=1)
                    count = len(gains)
                    assert count == int(rec['n'])
                    for name,signs in zip(('B','A','both'),(hit[:,0],hit[:,1],hit.all(axis=1))):
                        wins = int(signs.sum())
                        assert wins == int(rec['wins_'+name])
                        assert abs(wins/count - float(rec['frac_'+name])) < 1e-13
                    for col,name in enumerate(('B','A')):
                        # Sum Python integers to avoid overflow across tuples.
                        avg = Fraction(sum(gains[:,col].tolist()),denom*count)
                        assert abs(float(avg)-float(rec['mean_'+name])) < 1e-13
    assert not target and not variance
    print('Verified 720 archived scores, 240 allocation summaries and 63 variance rows.')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Python assertions must remain enabled')
    audit(Path(sys.argv[1]),Path(sys.argv[2]))
