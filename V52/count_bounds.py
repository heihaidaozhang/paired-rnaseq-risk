"""Find exact Brier gain bounds for fixed predictions and a shared event count.

Standard library only. Use --series 141571 or --forecasts FILE.csv.
Each row of the CSV is a feature and each column is a pilot forecast.
Provide column names on line one. Supply probabilities only, with no row names.
A variable benchmark must be specified separately for each pilot, never by gene.
See COUNT_BOUNDS.md for examples and limitations.
"""
import argparse
import csv
from decimal import Decimal, InvalidOperation
from fractions import Fraction
import gzip
import hashlib
import io
import json
import math
from pathlib import Path

HOME = Path(__file__).resolve().parent
MAPS = ('244679', '283313', '306437', '137430', '141571', '65832')
TOLERANCE = Fraction(1, 10**14)


def check(valid, message):
    if not valid:
        raise ValueError(message)


def probability(cell):
    """Parse a finite decimal as written, without rounding via binary floats."""
    try:
        d = Decimal(cell.strip())
    except (AttributeError, InvalidOperation, ValueError) as error:
        raise ValueError('Expected a decimal probability.') from error
    check(d.is_finite() and 0 <= d <= 1, 'Probabilities must be between 0 and 1.')
    check(len(d.as_tuple().digits) <= 100 and abs(d.as_tuple().exponent) <= 100,
          'Use no more than 100 decimal places or significant figures.')
    return Fraction(d)


def forecasts(reader):
    header = next(reader, None)
    check(header and all(x.strip() for x in header), 'Provide nonempty column headings.')
    header = [x.strip() for x in header]
    check(len(set(header)) == len(header), 'Duplicate forecast name.')
    data = []
    for i, row in enumerate(reader, 2):
        check(len(row) == len(header), f'Wrong number of entries on line {i}.')
        try:
            data.append([probability(cell) for cell in row])
        except ValueError as error:
            raise ValueError(f'Line {i}. {error}') from error
    check(data, 'Provide at least one row of predictions.')
    return data


def fixed_file(root, rel):
    checksums = root / 'SHA256SUMS.txt'
    table = {}
    for line in checksums.read_text(encoding='utf8').splitlines():
        digest, name = line.split('  ', 1)
        table[name] = digest
    content = (root / rel).read_bytes()
    check(hashlib.sha256(content).hexdigest() == table.get(rel), f'Check original file {rel}.')
    if rel.endswith('.gz'):
        content = gzip.decompress(content)
    return io.StringIO(content.decode('utf-8-sig'))


def study_data(root, study, history=False):
    """Load historical predictions on fixed feature support. No target labels."""
    check(study in MAPS, 'No such feature map.')
    mapping = csv.DictReader(fixed_file(root, f'payload/annotation/{study}.tsv'), delimiter='\t')
    take = [int(r['origin_position']) for r in mapping]
    check(len(set(take)) == len(take) > 0 and min(take) >= 1, 'Invalid feature map.')
    table = list(csv.DictReader(fixed_file(root, 'replay/origin.tsv.gz'), delimiter='\t'))
    check(len(table) == 5141 and max(take) <= len(table), 'Invalid historical input.')
    matched = [table[i-1] for i in take]
    P = [[probability(r[f'p{k+1}']) for k in range(14)] for r in matched]
    if not history:
        return P, None
    totals = [sum(int(r[f's{k+1}']) for r in matched) for k in range(14)]
    return P, [Fraction(sum(totals)-value, 13 * len(P)) for value in totals]


def bounds(P, constant=None):
    """Get exact lower and upper gain numerators, their common denominator and winning interval.

    P has features in rows and predictions in columns. P and constant are fractions.
    Gain is mean squared error of a constant per column minus that of P.
    """
    check(P and P[0], 'Provide a nonempty forecast matrix.')
    m, n = len(P), len(P[0])
    check(all(len(row) == n for row in P), 'Input is not rectangular.')
    check(all(0 <= p <= 1 for row in P for p in row), 'Invalid forecast probability.')
    if constant is None:
        constant = [sum(column, Fraction(0))/m for column in zip(*P)]
    check(len(constant) == n and all(0 <= x <= 1 for x in constant),
          'Specify one valid constant per forecast.')
    scale = 1
    for row in [*P, constant]:
        for v in row:
            scale *= v.denominator // math.gcd(scale, v.denominator)
    def encode(row):
        return [x.numerator*(scale//x.denominator) for x in row]
    c = encode(constant)
    total = sum(c)
    base = m*sum(x*x for x in c)
    slopes = []
    for row in P:
        p = encode(row)
        base -= sum(x*x for x in p)
        slopes.append(2*scale*(sum(p)-total))
    denom = m*n*scale**2
    slopes.sort()
    lower, upper = [base], [base]
    for lo, hi in zip(slopes, reversed(slopes)):
        lower.append(lower[-1] + lo)
        upper.append(upper[-1] + hi)
    yes = [k for k, val in enumerate(upper) if positive(val, denom)]
    check(not yes or yes[-1] - yes[0] + 1 == len(yes), 'Unexpected nonconsecutive range.')
    feasible = [yes[0], yes[-1]] if yes else None
    return lower, upper, denom, feasible


def positive(num, denom):
    return num*TOLERANCE.denominator > TOLERANCE.numerator*denom


def classify(lo, hi, denom):
    if not positive(hi, denom):
        return 'no assignment clears the threshold'
    if positive(lo, denom):
        return 'every assignment clears the threshold'
    return 'the assignment matters'


def summary(P, c=None, counts=None):
    low, high, denom, interval = bounds(P, c)
    out = dict(features=len(P), forecasts=len(P[0]), threshold='strictly greater than 1e-14',
               counts_allowing_gain_inclusive=interval)
    if counts:
        check(all(isinstance(k, int) and 0 <= k <= len(P) for k in counts),
              f'Each event count must be an integer from 0 to {len(P)}.')
        out['panels'] = [dict(events=k, minimum=low[k]/denom, maximum=high[k]/denom,
                              conclusion=classify(low[k], high[k], denom)) for k in counts]
        L, H = (sum(v[k] for k in counts) for v in [low, high])
        D = denom*len(counts)
        out['panel_average'] = dict(minimum=L/D, maximum=H/D, conclusion=classify(L, H, D))
    return out, (low, high, denom)


def cli():
    parser = argparse.ArgumentParser(description=__doc__)
    inp = parser.add_mutually_exclusive_group(required=True)
    inp.add_argument('--series', choices=MAPS, help='Read archived forecasts on the mapped feature list.')
    inp.add_argument('--forecasts', type=Path, help='CSV with a header. One feature per row.')
    cmp = parser.add_mutually_exclusive_group()
    cmp.add_argument('--history', action='store_true', help='Use historical leave-one-panel-out rates with --series.')
    cmp.add_argument('--constants', nargs='+', help='One fixed probability per column, in order.')
    parser.add_argument('--counts', nargs='+', type=int, help='Optional event counts, one per panel.')
    parser.add_argument('--curve', type=Path, help='Write integer numerators and denominator to a new CSV.')
    args = parser.parse_args()
    try:
        if args.series:
            P, constant = study_data(HOME, args.series, args.history)
        else:
            check(not args.history, 'Use --history only with a supplied series.')
            with args.forecasts.open('r', encoding='utf-8-sig', newline='') as src:
                P = forecasts(csv.reader(src))
            constant = None
        if args.constants:
            constant = [probability(x) for x in args.constants]
        report, (lo, hi, d) = summary(P, constant, args.counts)
        report['comparator'] = 'historical rates' if args.history else ('fixed constants' if args.constants else 'own means')
        if args.series:
            report['feature_map'] = 'GSE'+args.series
            if args.series == '65832':
                report['role'] = 'sensitivity only, earlier cohort'
        if args.curve:
            with args.curve.open('x', encoding='utf8', newline='') as file:
                w = csv.writer(file, lineterminator='\n')
                w.writerow(['events', 'lower_numerator', 'upper_numerator', 'denominator', 'positive_gain_possible'])
                for k, (a,b) in enumerate(zip(lo,hi)):
                    w.writerow([k, a, b, d, int(positive(b,d))])
        print(json.dumps(report, indent=2, allow_nan=False))
    except (OSError, ValueError, KeyError, csv.Error) as error:
        parser.error(str(error))


if __name__ == '__main__':
    cli()
