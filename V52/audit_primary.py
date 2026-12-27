"""Read-only audit of both primary comparisons. No installed packages or network.
Use Python 3.11 or newer. Optional --json writes JSON to standard output.
Inputs comprise the fixed discovery statistics, feature summaries and cohort review.
This reader does not fit a model to counts or use the workflow or expected outputs.
"""
from pathlib import Path
from itertools import combinations, groupby
from math import fsum
from functools import lru_cache
import argparse, csv, gzip, hashlib, io, json

ROOT = Path(__file__).resolve().parent
EPS = 1e-14
LARGE = ('177040', '137143', '193677', '141221', '116006')
TRANSFER = ('244679', '283313')
AD = ('137430', '141571', '65832')


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(name, sep=','):
    data = (ROOT / name).read_bytes()
    require(hashlib.sha256(data).hexdigest() == manifest[name], name + ' changed')
    if name.endswith('.gz'):
        data = gzip.decompress(data)
    return list(csv.DictReader(io.StringIO(data.decode('utf-8-sig')), delimiter=sep))


def avg(values):
    values = list(values)
    return fsum(values) / len(values)


def partition(p, y):
    """Literal 28 allocations by 15 learning splits. A pair is two 12-person blocks."""
    universe = tuple(range(8))
    raw, corrected = {}, {}
    for pair in combinations(universe, 2):
        i, j = pair
        raw[pair] = ((p[i] - y[j])**2 + (p[j] - y[i])**2) / 2
        corrected[pair] = raw[pair] - (y[i] - y[j])**2 / 2

    @lru_cache(None)
    def subtract(four):
        gain = []
        for a in combinations(four, 2):
            b = tuple(x for x in four if x not in a)
            # Compare each candidate on a with the corrected reference on b.
            gain.append((raw[a] - corrected[b])**2 - (corrected[a] - corrected[b])**2)
        return avg(gain) > EPS

    direct, split, averaged = [], [], []
    for hold in raw:
        h = corrected[hold]
        six = tuple(i for i in universe if i not in hold)
        c = max(0., avg(corrected[a] for a in combinations(six, 2)))
        direct.append((c - h)**2)
        estimates = []
        for pair in combinations(six, 2):
            four = tuple(i for i in six if i not in pair)
            estimates.append(corrected[pair] if subtract(four) else raw[pair])
        split.append(avg((v - h)**2 for v in estimates))
        averaged.append((avg(estimates) - h)**2)
    return avg(direct), avg(split), avg(averaged)


def procedure(e):
    records = rows(f'replay/main{e}.csv')
    main = [r for r in records if float(r['alpha']) == float(r['beta']) == .05]
    require(len(main) == 8 and len({r['draw'] for r in main}) == 8, e + ' expected eight partitions')
    n = int(main[0]['rows'])
    require(all(int(r['rows']) == n and r['study'] == e for r in main), e + ' inconsistent list')
    if not n:
        return dict(study=e, discoveries=0, gap=None, passes=False)
    loss = []
    for row in main:
        p, y = (([float(row[f'{letter}{j}']) for j in range(8)]) for letter in 'py')
        require(all(0 <= w <= 1 for w in p + y), e + ' out of range')
        loss.append(partition(p, y))
    direct, split, averaged = map(avg, zip(*loss))
    return dict(study=e, discoveries=n, direct=direct, split=split, averaged=averaged,
                gap=split-direct, removed=split-averaged, passes=split-direct > EPS)


def rank_loss(p, y):
    positives = sum(y)
    negatives = len(y) - positives
    if not positives or not negatives:
        return None
    seen = 0
    concordant = 0.
    for _, ties in groupby(sorted(zip(p, y)), key=lambda x: x[0]):
        ys = [r[1] for r in ties]
        wins = sum(ys)
        misses = len(ys) - wins
        concordant += wins * (seen + misses / 2)
        seen += misses
    return 1 - concordant / (positives * negatives)


def transfer(e, origin, external, count):
    key = '306437M' if e == '306437' else e
    lab = rows(f'replay/target{key}.tsv.gz', '\t')
    match = rows(f'payload/annotation/{e}.tsv', '\t')
    ids = [int(r['row']) for r in lab]
    require(ids == [int(r['origin_position']) for r in match], e + ' mapping mismatch')
    require(len(ids) == len(set(ids)) and min(ids) >= 1 and max(ids) <= len(origin), e + ' source rows')
    require(len({r['target_row'] for r in match}) == len(ids), e + ' target rows')
    pilots = range(1, 15)
    p = [[float(origin[j-1][f'p{i}']) for j in ids] for i in pilots]
    m = [avg(int(origin[j-1][f's{i}']) for j in ids) for i in pilots]
    h = [(fsum(m) - v) / 13 for v in m]
    y = [[int(t[f'y1_{u}']) for t in lab] for u in range(1, count // 12 + 1)]
    require(all(v in (0, 1) for block in y for v in block), e + ' invalid events')
    brier, own, historical, ranks, absolute = [], [], [], [], []
    for pilot, rate in zip(p, h):
        q = avg(pilot)
        for block in y:
            brier.append(avg((f-z)**2 for f, z in zip(pilot, block)))
            own.append(avg((q-z)**2 for z in block))
            historical.append(avg((rate-z)**2 for z in block))
            absolute.append(abs(q - avg(block)))
            rank = rank_loss(pilot, block)
            if rank is not None:
                ranks.append(rank)
    predicted, observed = avg(map(avg, p)), avg(map(avg, y))
    gain = avg(own) - avg(brier)
    coverage = len(ids) / len(origin)
    return dict(study=e, external=external, mapped=len(ids), coverage=coverage, panels=len(y),
                predicted=predicted, observed=observed, bias=predicted-observed,
                brier=avg(brier), gain=gain, historical=avg(historical), rateMAE=avg(absolute),
                rankLoss=avg(ranks) if ranks else None)


def main():
    plan = rows('payload/study_selection.csv')
    n = {s['series'][3:]:int(s['pairs']) for s in plan}
    population = rows('payload/population_review.csv')
    eligible = {r['series'][3:] for r in population if r['classification'] == 'external'}
    risk = [procedure(e) for e in LARGE]
    raw = rows('replay/origin.tsv.gz', '\t')
    require(len(raw) == 5141, 'Historical source dimension')
    skin = [transfer(e, raw, e in eligible, n[e]) for e in TRANSFER + ('306437',) + AD]
    a = sum(r['passes'] and r['study'] in eligible for r in risk)
    b = sum(r['external'] and r['gain'] > EPS and r['coverage'] >= .5 for r in skin if r['study'] in TRANSFER)
    c = [r for r in skin if r['study'] in AD and r['bias'] > EPS and r['coverage'] >= .5]
    study_count = len(eligible)
    pair_count = sum(n[e] for e in eligible)
    first = sum(108 if e in LARGE else 12*(n[e]//12) for e in eligible)
    return dict(externalStudies=study_count, eligiblePairs=pair_count, firstAssignmentPairs=first,
                largeSuccesses=a, largePass=a==len(LARGE), transfersPassed=b, transferPass=b==len(TRANSFER),
                atopicPositiveSigns=len(c), atopicExternal=sum(r['external'] for r in c),
                atopicComplete=sum(r['external'] for r in c)==len(AD), procedure=risk, forecasts=skin)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--json', action='store_true')
    jsonout = parser.parse_args().json
    manifest = {k: h for h, k in (s.split('  ', 1) for s in (ROOT/'SHA256SUMS.txt').read_text(encoding='utf8').splitlines())}
    d = main()
    if jsonout:
        print(json.dumps(d, indent=2, allow_nan=False))
    else:
        print('External studies {externalStudies}, pairs eligible {eligiblePairs}, first assignments {firstAssignmentPairs}'.format(**d))
        print('Primary 1. Split minus direct squared disagreement, positive favors direct')
        for r in d['procedure']:
            val = 'empty discovery' if r['gap'] is None else f"{r['gap']:+.8f}"
            print(f"  GSE{r['study']}   {r['discoveries']:5d} genes   {val}")
        print('Criterion    {largeSuccesses}/5    met = {largePass}'.format(**d))
        print('Primary 2. First two rows only. Brier gain against own mean and errors on mapped genes')
        print('  Series        mapped    gain        Brier    history       bias   rank loss')
        for r in d['forecasts']:
            suffix = '' if r['external'] else '  reused cohort'
            rank = '     NA' if r['rankLoss'] is None else f"{r['rankLoss']:7.4f}"
            print(f"  GSE{r['study']:<8}  {r['mapped']:5d}   {r['gain']:+.5f}    {r['brier']:.5f}   {r['historical']:.5f}    {r['bias']:+.2%}   {rank}"+suffix)
        print('Criterion    {transfersPassed}/2    met = {transferPass}'.format(**d))
        print('Later atopic check. Positive signs {atopicPositiveSigns}/3. With external credit {atopicExternal}/3. Complete = {atopicComplete}'.format(**d))
        print('Derived inputs only. Clinical provenance is a reviewed input. Use the count route to refit the assays.')
