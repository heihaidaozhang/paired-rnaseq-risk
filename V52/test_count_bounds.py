"""Checks for count_bounds.py using exact loss on all small binary outcomes.

Run with plain Python 3.11 or later. Use --archive to include the supplied data.
"""
import argparse
import csv
import itertools
from fractions import Fraction
import random
import unittest
from pathlib import Path
import count_bounds as cb

ROOT = Path(__file__).resolve().parent


class SmallCases(unittest.TestCase):
    def test_tolerance(self):
        self.assertFalse(cb.positive(1, 10**14))
        self.assertTrue(cb.positive(1, 10**14 - 1))
        self.assertFalse(cb.positive(-1, 10**14))
        self.assertEqual(cb.classify(0, 1, 10**14), 'no assignment clears the threshold')

    def test_all_constant(self):
        a, b, _, interval = cb.bounds([[Fraction(1, 7), Fraction(3, 4)]]*3)
        self.assertEqual(a, [0]*4)
        self.assertEqual(a, b)
        self.assertIsNone(interval)

    def test_known(self):
        p = cb.forecasts(iter([['trial'], ['0.1'], ['0.9']]))
        a, b, d, interval = cb.bounds(p)
        self.assertEqual(interval, [1,1])
        self.assertEqual([Fraction(v,d) for v in a], [Fraction(-4,25), Fraction(-14,25), Fraction(-4,25)])
        self.assertEqual(Fraction(b[1], d), Fraction(6,25))
        s, _ = cb.summary(p, counts=[0,1,2])
        self.assertEqual(s['panel_average']['conclusion'], 'no assignment clears the threshold')

    def test_invalid(self):
        for rows in [[], [['x']], [['x','x'],['0','1']], [[''],['1']], [['x'], ['+Infinity']],
                     [['x'],['NaN']], [['x'],['-1']], [['x'],['1.001']], [['x'],['']], [['x'],['.4','1']]]:
            with self.assertRaises(ValueError):
                cb.forecasts(iter(rows))
        for count in [[-1],[2]]:
            with self.assertRaises(ValueError):
                cb.summary([[Fraction(1,10)]], counts=count)
        with self.assertRaises(ValueError):
            cb.bounds([[Fraction(1,10)]], [Fraction(1,2)]*2)

    def test_bruteforce(self):
        generator = random.Random(17103)
        for m in range(1,10):
            p = [[Fraction(generator.randint(0,7), 7) for _ in range(3)] for _ in range(m)]
            c0 = [sum(col)/m for col in zip(*p)]
            for c in (None, [Fraction(1,4), Fraction(1), Fraction(3,7)]):
                const = c if c is not None else c0
                groups = [[] for k in range(m+1)]
                for labels in itertools.product([0,1], repeat=m):
                    value = sum((z-y)**2-(x-y)**2
                                for row,y in zip(p,labels) for z,x in zip(const,row)) / (m*3)
                    groups[sum(labels)].append(value)
                a,b,d,interval = cb.bounds(p,c)
                self.assertEqual([Fraction(x,d) for x in a], [min(g) for g in groups])
                self.assertEqual([Fraction(x,d) for x in b], [max(g) for g in groups])
                good = [k for k,t in enumerate(groups) if max(t)>cb.TOLERANCE]
                self.assertEqual(interval, [min(good),max(good)] if good else None)


def archived():
    def read(file):
        with (ROOT/'expected'/(file+'.csv')).open(encoding='utf8', newline='') as f:
            return list(csv.DictReader(f))
    sums, panels = read('yield_summary'), read('yield_panels')
    cb.check(len(sums)==16 and len(panels)==624, 'Incomplete archive')
    numbers = []
    matches = 0
    for series in cb.MAPS:
        for history in [False, True]:
            p,c = cb.study_data(ROOT,series,history)
            lo,hi,d,win = cb.bounds(p,c)
            br = 'history' if history else 'own'
            for r in sums:
                if (r['study'],r['benchmark'])!=(series,br):
                    continue
                matches += 1
                interval = ([int(r['smallestWinCount']),int(r['largestWinCount'])]
                            if r['smallestWinCount'] else None)
                cb.check(win==interval and len(p)==int(r['mapped']), f'Wrong interval for {series}')
                for t in panels:
                    if (t['study'],t['view'],t['benchmark'])!=(series,r['view'],br):
                        continue
                    k = int(t['events'])
                    cb.check((not cb.positive(hi[k],d))==(t['cannotWin']=='True'), 'Classification changed')
                    numbers.append(max(abs(lo[k]/d-float(t['lowerLimit'])),abs(hi[k]/d-float(t['upperLimit']))))
    cb.check(matches==16 and len(numbers)==624 and max(numbers)<1e-13, 'Archive check failed')
    print('Intervals', matches, 'panel comparisons', len(numbers), 'maximum error', max(numbers))


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive',action='store_true')
    cli=parser.parse_args()
    run=unittest.main(argv=['test_count_bounds.py'],exit=False)
    if not run.result.wasSuccessful():
        raise SystemExit(1)
    if cli.archive:
        archived()
