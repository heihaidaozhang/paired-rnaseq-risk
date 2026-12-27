"""Audit the denominators of the external RNA-seq tests without reading outcomes.
Standard library only. All participant numbers are study-local positions. Read
the cohort adjudication as a human input, not as an inference about identities.
"""
import argparse
from collections import Counter
import csv
from datetime import datetime
from hashlib import sha256
import io
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
PLANS = ('Protocol', 'Source', 'Analysis', 'Extension', 'Atopic')
LARGE = ('177040', '137143', '193677', '141221', '116006')
SKIN = ('244679', '283313')
MIX = ('306437',)
LATER = ('137430', '141571', '65832')
SOURCE = '154200'


def check(condition, reason):
    if not condition:
        raise ValueError(reason)


def digest_map(text):
    result = {}
    for line in text.splitlines():
        h, path = line.split('  ', 1)
        check(len(h) == 64 and path not in result, 'Digest record ' + path)
        result[path] = h
    return result


class Reader:
    def __init__(self):
        self.records = digest_map((ROOT/'SHA256SUMS.txt').read_text(encoding='utf8'))
        self.plans = {}
        self.checked = set()
        self.times = {}
        for stage in PLANS:
            name = 'plan/' + stage
            m = self.read(name + '.sha256')
            self.plans[stage] = digest_map(m)
            self.times[stage] = self.read(name + '.utc', stage).strip()
        times = [datetime.fromisoformat(self.times[s]) for s in PLANS]
        check(all(x.tzinfo for x in times) and times == sorted(set(times)), 'Order of local seals')
        for child, parent in [('Source', 'Protocol'), ('Analysis', 'Protocol'), ('Analysis', 'Source'),
                              ('Extension', 'Analysis'), ('Atopic', 'Analysis'), ('Atopic', 'Extension')]:
            self.read('plan/' + parent + '.sha256', child)
        for tag, doc in [('Protocol', 'Protocol'), ('Analysis', 'Roster'), ('Extension', 'Extension'),
                         ('Atopic', 'Atopic'), ('Atopic', 'AtopicQC')]:
            self.read('plan/' + doc + '.md', tag)

    def read(self, name, stage=None):
        data = (ROOT/name).read_bytes()
        h = sha256(data).hexdigest()
        check(self.records.get(name) == h, 'Package digest ' + name)
        if stage:
            check(self.plans[stage].get(name) == h, 'Local plan ' + stage + ' ' + name)
            self.checked.add((stage, name))
        return data.decode('utf-8-sig')

    def table(self, name):
        records = list(csv.DictReader(io.StringIO(self.read('payload/' + name + '.csv'))))
        result = {x['series'].removeprefix('GSE'): x for x in records}
        check(len(result) == len(records), 'Number of distinct series in ' + name)
        return result


def partition(job, label, panels, discovery=None):
    """Each block is counted once, even when its six pilots appear in two jobs."""
    occupied = set() if discovery is None else set(discovery)
    for k in range(panels):
        current = job.pop(label + 'Y' + str(k))
        check(len(current) == 12 and not occupied.intersection(current), 'Within-assignment overlap')
        if discovery is not None:
            pilot = job.pop(label + 'P' + str(k))
            check(discovery <= pilot and len(pilot) == 18 and (pilot - discovery) <= current,
                  'The six additional observations must come from the corresponding block')
        occupied.update(current)
    return occupied


def reconstruct(reader, e, listing, classification):
    large = e in LARGE
    historical = e == SOURCE
    stage = 'Extension' if e in MIX else 'Atopic' if e in LATER else 'Analysis'
    cfg = reader.read('ext/' + e + '.cfg', stage).split()
    n = int(cfg[2])
    check(cfg[0] == e and n == int(listing['pairs']) and int(cfg[3]) == int(listing['matrixRows']),
          'Public selection differs from scheduled dimensions ' + e)
    ident = ('main' if large else 'hist' if historical else 'bridge') + e
    path = 'ext/' + ident + '.txt'
    jobs = {}
    for line in reader.read(path, stage).splitlines():
        tag, *values = line.split()
        people = list(map(int, values))
        check(tag not in jobs and len(people) == len(set(people)) and 1 <= min(people) <= max(people) <= n,
              'Invalid within-study positions in ' + ident)
        jobs[tag] = set(people)
    if historical:
        reader.read(path, 'Source')
    discovery = jobs.pop('0D' if large else 'D') if historical or large else None
    if discovery is not None:
        check(len(discovery) == 12, 'Discovery size ' + e)
    draws = 1 if historical else 8 if large else 24
    panels = 14 if historical else 8 if large else n // 12
    first = None
    frequency = Counter()
    for j in range(draws):
        tag = '' if historical else ('M' if e in MIX else '') + str(j)
        pos = partition(jobs, tag, panels, discovery)
        frequency.update(pos)
        if j == 0:
            first = len(pos)
        if e in MIX:
            a, b = (partition(jobs, k + str(j), 1) for k in ('P', 'A'))
            check(not a & b, 'Diagnostic subsets share a participant')
            # These views do not provide additional study-level credit.
    check(not jobs, 'Unassigned roles ' + e)
    check(classification in ('source', 'external', 'overlap'), 'Unknown population status')
    check(historical == (classification == 'source'), 'Historical status')
    return dict(series='GSE'+e, role=listing['role'], population=classification,
                earlierCatalogueOnly=listing['earlierCatalogueOnly']=='1', eligible=n, assignments=draws, first=first, distinct=len(frequency),
                usedAgain=sum(v > 1 for v in frequency.values()), unused=n-len(frequency))


def report():
    reader = Reader()
    studies = reader.table('study_selection')
    decisions = reader.table('population_review')
    all_codes = (SOURCE,) + LARGE + SKIN + MIX + LATER
    check(set(all_codes) == studies.keys() == decisions.keys(), 'Study inventory mismatch')
    items = [reconstruct(reader, e, studies[e], decisions[e]['classification']) for e in all_codes]
    def group(names):
        current = [d for d in items if d['series'][3:] in names and d['population'] == 'external']
        return dict(studies=len(current), **{field:sum(d[field] for d in current)
                     for field in ('eligible', 'first', 'distinct', 'usedAgain', 'unused')})
    # Additional descriptive check, specified after outcomes. The original denominator remains.
    new = {d['series'][3:] for d in items if not d['earlierCatalogueOnly']}
    totals = dict(fixedProcedure=group(LARGE), fixedForecasts=group(SKIN), secondary=group(MIX+LATER),
                  allExternal=group(all_codes), procedureWithoutPriorListings=group(new.intersection(LARGE)),
                  externalWithoutPriorListings=group(new))
    return dict(studies=items, totals=totals, localTimes=reader.times,
                planFileChecks=len(reader.checked))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--json', action='store_true')
    if p.parse_args().json:
        print(json.dumps(report(), indent=2, allow_nan=False))
    else:
        data = report()
        print('Series     Population  Eligible  First  Distinct  Reused  Unused')
        row = '{:10} {:11} {:8d} {:6d} {:9d} {:7d} {:7d}'
        for d in data['studies']:
            print(row.format(d['series'], d['population'], *(d[k] for k in ('eligible','first','distinct','usedAgain','unused'))))
        print('Totals among external studies only')
        for k, d in data['totals'].items():
            print(k, *[f'{name}={n}' for name, n in d.items()])
        print('The last two totals are descriptive subsets defined after reviewing outcomes.')
        print(data['planFileChecks'], 'file-to-plan digest checks. Dates are local records.')
        print('Reused counts within-study positions used in at least two assignments.')
        print('Source, overlapping populations and repeated diagnostic subgroups add no external credit.')
        print('These data cannot verify identities across studies. No outcome files were read.')
