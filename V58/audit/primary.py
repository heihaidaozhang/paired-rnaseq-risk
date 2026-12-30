"""Independent V58 primary replay. No imports from the prediction or evaluation programs.

Uses the supplied paired R fits and frozen parameters. Checks their downstream
interpretation, not the internals of the R differential expression algorithms.
"""
import argparse
import csv
import hashlib
import json
import os
import re
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.special import expit, logit

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT/'audit'
DEV = ('244679','283313','306437','137430','141571')
A54 = ('197056','268958','157194')
A55 = ('330551','193309','151243','155176','311770')
A57 = ('249027','213761','147704','300278')
HIST = A54+A55+A57
EXT = ('145091','145092','287022')
PARTNER = {'249027':'213761','213761':'249027'}
MARKS = 'IL17A IL17F IL19 IL36G DEFB4A CXCL1 CXCL2 CXCL8 CCL20 LCN2 PI3 S100A7 S100A8 S100A9'.split()
BASE = ('Gene','Main')
MODELS = BASE+('GeneCal','MainCal')
CORE = ('A','B','full')
METRICS = ('observed','forecast','brier','mae','bias')
EPS = 1.e-10
V57 = Path(os.getenv('V57', ROOT/'upstream/V57' if (ROOT/'upstream/V57').exists() else ROOT.parent/'Panel验证规模V57')).resolve()
def upstream(k, alt):
    nested = V57/'upstream'/k
    return Path(os.getenv(k, nested if nested.exists() else ROOT.parent/alt)).resolve()

V55 = upstream('V55','Panel冻结验证V55')
V54 = upstream('V54','Panel信息成本V54')
B = V55/'base52'
COUNTS = B/'ext' if (B/'ext/244679.bin').exists() else ROOT.parent/'Panel独立外部验证V52/ext'


def rows(file):
    with file.open(encoding='utf-8-sig', newline='') as fh:
        yield from csv.DictReader(fh)


def must(condition, *details):
    if not condition:
        raise AssertionError(details)


def add(table, key, value):
    must(key not in table, 'duplicate key', key)
    table[key] = value


def keys_match(computed, expected, name):
    must(computed.keys() == expected.keys(), name, 'unexpected', list(computed.keys()-expected.keys())[:3],
         'not in audit', list(expected.keys()-computed.keys())[:3])


def compare(computed, expected, name, tol=EPS):
    keys_match(computed, expected, name)
    err = defaultdict(float)
    for key, vals in computed.items():
        for metric, value in vals.items():
            other = expected[key][metric]
            if isinstance(value, str):
                must(value == other, name, key, metric, value, other)
            else:
                distance = abs(value-float(other))
                must(distance <= tol, name, key, metric, value, other)
                err[metric] = float(max(distance,err[metric]))
    return dict(rows=len(computed), max_abs=dict(err))


def digest(p, places):
    return hashlib.sha256(np.asarray(p.round(places),dtype='<f8').tobytes()).hexdigest()


def files(e):
    if e in DEV:
        return COUNTS
    if e in HIST:
        if e in A57:
            return V57/'frozen_importers/inputs'
        return (V54 if e in A54 else V55)/'geo54/inputs'
    return ROOT/'psoriasis/inputs'


@lru_cache(None)
def dims(e):
    cfg = (files(e)/(e+'.cfg')).read_text().split()
    return int(cfg[2]),int(cfg[3])


@lru_cache(None)
def index(e):
    if e in DEV:
        names = np.load(B/'payload/labels.npz')[e].tolist()
    else:
        names = np.load(files(e)/(e+'.npy')).tolist()
    must(len(names)==dims(e)[1], 'label count', e)
    keep = Counter(names)
    return {v:i for i,v in enumerate(names) if v and keep[v]==1}


@lru_cache(None)
def mapping(e):
    a,t = index(PARTNER.get(e,e)), index(e)
    good = a.keys() & t.keys()
    ix = np.flatnonzero(source['unique'] & np.isin(source['symbol'],list(good)))
    symbols = source['symbol'][ix]
    must(len(ix)>=2571, 'mapping', e)
    return ix, np.array([a[g] for g in symbols]), np.array([t[g] for g in symbols])


@lru_cache(None)
def permutations(e):
    gen = np.random.default_rng((570000 if e in HIST else 580000)+int(e))
    return [gen.permutation(dims(e)[0]) for _ in range(6 if e in DEV else 12)]


def file_key(e, people):
    word = e+'_fit_'+','.join(str(1+int(i)) for i in people)
    return hashlib.sha256(word.encode()).hexdigest()[:24]


def check_role(row):
    e, j, role, m = row['study'], int(row['assignment']), row['role'], int(row['m'])
    u = PARTNER.get(e,e)
    must(u==row['auxiliary'], 'auxiliary', row)
    if j>12:
        must(u==e and e in EXT, 'unexpected extra assignment', row)
        start = (j-12)*18
        sample = permutations(e)[0][start:start+18].copy()
    elif u!=e:
        sample = np.r_[permutations(u)[j-1][:6],permutations(e)[j-1]]
    else:
        sample = permutations(e)[j-1].copy()
    swap = re.fullmatch(r'swap([0-9]+)(A|B|full)',role)
    if swap:
        must(j==1 and e in ('197056','268958'), 'unexpected substitution', row)
        sample[int(swap[1])] = sample[18]
        role = swap[2]
    who = sample[:6]
    target = {'A': sample[6:12], 'B': sample[12:18], 'full': sample[6:18], 'curve':sample[6:6+m],
              'guide6':sample[18:24], 'guide12':sample[18:30]}[role]
    if role.startswith('guide'):
        must(e in EXT and j<=12 and not set(target).intersection(sample[:18]),'guide overlap',row)
    must(len(who)==6 and len(target)==m and len(set(target))==m, 'incomplete roles', row)
    must(e!=u or not set(who).intersection(target), 'overlap', row)
    must(row['aux']==file_key(u,who), 'auxiliary digest', row)
    old = e in HIST and role in CORE and (not swap or int(swap[1])<6)
    must(row['target']==('V57' if old else file_key(e,target)), 'outcome digest', row)
    return tuple(who)


@lru_cache(8)
def logits(e, people):
    u = PARTNER.get(e,e)
    n,d = dims(u)
    kind = '<f8' if u in ('145091','145092') else '<i4'
    path = files(u)/(u+'.bin')
    must(path.stat().st_size==2*n*d*np.dtype(kind).itemsize, 'raw size',u)
    counts = np.memmap(path, mode='r', dtype=kind,shape=(2,n,d))
    x = counts[:,list(people),:].astype('float64')
    must(np.all(x>=0) and np.all(np.isfinite(x)), 'invalid raw data',u)
    v = np.log2(1e6*x/x.sum(axis=-1,keepdims=True)+.5)
    difference = v[0]-v[1]
    src, local, _ = mapping(e)
    aligned = difference[:,local]*source['sg'][src]
    mu = aligned.sum(0)/6
    variance = np.square(aligned-mu).sum(0)/5
    z = np.clip(mu/np.sqrt((variance+.25)/6),-6,6)
    marker_ix = [index(u)[g] for g in MARKS if g in index(u)]
    must(marker_ix, 'no marker coverage',u)
    score = difference[:,marker_ix].mean()/3
    if e=='306437':
        diagnosis = 2*np.mean(np.asarray(people)<20)-1
    else:
        diagnosis = 1 if e in DEV[:2]+A54[:2]+EXT else -1
    # The complementary thirteen pilots supply history with a half-count adjustment.
    y = source['y'][:,src].astype(float)
    t = .5*logit(source['p'][:,src]).clip(-6,6)
    history = .5*logit((.5 + y.sum(axis=0) - y)/14)
    out = {}
    for model in BASE:
        b = params[model]
        logodds = b[0]+b[1]*t+b[2]*history
        if model=='Gene':
            logodds = logodds + b[3]*(.5*z)
        else:
            logodds += b[3]*diagnosis
            logodds += b[4]*score
            logodds += b[5]*(.5*z)
            logodds += b[6]*(4*((z>1).mean()-.5))
        must(np.isfinite(logodds).all() and logodds.shape==(14,len(src)), 'logits', e)
        out[model] = logodds
    return out


def bh(p):
    order = np.argsort(p)
    raw = p[order]*(len(p)/np.arange(1,len(p)+1))
    out = np.empty_like(raw)
    out[order] = np.minimum(1,np.minimum.accumulate(raw[::-1])[::-1])
    return out


def labels(row):
    e = row['study']
    d = dims(e)[1]
    src, _, keep = mapping(e)
    if row['target']=='V57':
        folder = V57/('private/new' if e in A57 else 'private')
        path = folder/(e+'_'+row['assignment']+'.bin')
        slot = next(i for i,suffix in enumerate(CORE) if row['role'].endswith(suffix))
        z = np.memmap(path, mode='r',dtype='<f8',shape=(3,8,d))[slot]
        tested = z[0].astype(bool)
        for raw,adjusted in ((1,3),(4,6)):
            expected = np.ones(d)
            expected[tested] = bh(z[raw,tested])
            must(np.allclose(expected,z[adjusted],atol=1e-12,rtol=0),'V57 BH',path,slot)
        q,l,v,w = z[[3,2,6,5]][:,keep]
    else:
        path = ROOT/'private'/(row['target']+'.bin')
        q,l,v,w = np.fromfile(path,dtype='<f8').reshape(6,d)[:4,keep]
    must(np.isfinite([q,l,v,w]).all() and min(q.min(),v.min())>=0 and max(q.max(),v.max())<=1,'R output',path)
    sg = source['sg'][src]
    edge = (q<=.05)&(sg*l>0)
    return {'QL':edge, 'Voom':(v<=.05)&(sg*w>0), 'Effect': edge & (np.abs(l)>=1)}


def loss(p, y):
    rate = y.sum()/len(y)
    mean = p.mean(1)
    return dict(observed=rate, forecast=mean.mean(), brier=np.square(p-y).mean(),
                mae=np.mean(np.abs(mean-rate)), bias=np.mean(mean-rate))


def old_scores():
    prior, pins = {}, {}
    for arm, tag in (('results','plan'),('additional','external')):
        f = V57/arm/'scores.csv'
        if not f.exists():
            f = V57/'expected'/arm/'scores.csv'
        for r in rows(f):
            if int(r['assignment'])<=12 and r['method'] in BASE:
                add(prior,(r['study'],int(r['assignment']),r['role'],r['method']),r)
        for r in rows(V57/tag/'predictions.csv'):
            if int(r['assignment'])<=12 and r['method'] in BASE:
                add(pins,(r['study'],int(r['assignment']),r['method']),r['digest'])
    return prior,pins


def preflight():
    expected_grid('plan')
    prior, pins = old_scores()
    values, hashes = {}, {}
    for r in rows(ROOT/'plan/roles.csv'):
        who = check_role(r)
        e,j,role = r['study'],int(r['assignment']),r['role']
        if e in DEV or role not in CORE:
            continue
        target = labels(r)['QL']
        for model, theta in logits(e,who).items():
            p = expit(theta)
            if role=='full':
                add(hashes,(e,j,model),digest(p,10))
            add(values,(e,j,role,model),loss(p,target))
    out = compare(values,prior,'V57 archived scores')
    keys_match(hashes,pins,'V57 frozen matrices')
    out['exact_hashes'] = sum(v==pins[k] for k,v in hashes.items())
    out['matrices'] = len(hashes)
    must(out['exact_hashes']==out['matrices'], 'prediction hash mismatch', [k for k,v in hashes.items() if v!=pins[k]][:5])
    return out


def expected_grid(arm):
    """Reject missing and duplicated series, planned roles or curves, even if both result files omit them."""
    records = {}
    for r in rows(ROOT/arm/'roles.csv'):
        add(records,(r['study'], int(r['assignment']), r['role'],int(r['m'])),True)
    grid = {}
    studies = {r['study'] for r in rows(ROOT/arm/'inputs.csv')}
    for e in studies:
        if e in EXT:
            # Every other disjoint block in the first permutation has its own index 13 and up.
            count = 12+dims(e)[0]//18-1
        else:
            count = 6 if e in DEV else 12
        for j in range(1,count+1):
            if e not in DEV:
                for k,m in zip(CORE,(6,6,12)):
                    add(grid,(e,j,k,m),True)
            if e in EXT and j<=12:
                for m in (6,12):
                    add(grid,(e,j,'guide'+str(m),m),True)
            if e in DEV or j<=3:
                capacity = dims(e)[0]-(0 if e in PARTNER else 6)
                sizes = (4,6,8,10,12,16,20,24,32) if e in DEV else (4,8,10,16,20,24,32)
                for m in sizes:
                    if m<=capacity:
                        add(grid,(e,j,'curve',m),True)
            if j==1 and e in A54[:2]:
                for role, slots in [('A',range(12)), ('B',list(range(6))+list(range(12,18))),('full',range(18))]:
                    for i in slots:
                        add(grid,(e,j,'swap'+str(i)+role,12 if role=='full' else 6),True)
    keys_match(grid,records,'planned roles')


source = dict(np.load(B/'payload/frozen_source.npz'))
params = {r['term']: [float(r['b'+str(i)]) for i in range(9) if r['b'+str(i)]]
          for r in rows(V55/'results/parameters.csv') if r['omitted']=='All' and r['term'] in BASE}


def newton(x,y,w,check=None):
    """Solve the intercept and ridge slope using analytic moments and safeguarded Newton steps."""
    def stats(b):
        v = b[0]+b[1]*x
        pred = expit(v)
        residual = w*(pred-y)
        slope = w*pred*(1-pred)
        grad = np.array([residual.sum(), np.sum(residual*x)+.001*b[1]])
        h11 = np.sum(slope*x)
        hess = np.array([[slope.sum(),h11], [h11,np.sum(slope*x*x)+.001]])
        cost = np.sum(w*(np.logaddexp(0,v)-y*v))+.0005*b[1]**2
        return cost, grad, hess
    b = np.zeros(2)
    for iteration in range(50):
        score,g,h = stats(b)
        if np.max(abs(g))<1.e-11:
            break
        step = np.linalg.solve(h,g)
        while stats(b-step)[0]>score+1.e-15 and np.linalg.norm(step)>1.e-10:
            step *= .5
        b -= step
    optimum, g, h = stats(b)
    must(np.max(np.abs(g))<1.e-9 and np.linalg.det(h)>0, 'Newton solver',b,g)
    if check is None:
        return b
    score, grad, _ = stats(np.array(check))
    diff = abs(b-np.array(check)).max()
    must(np.max(np.abs(grad))<1.e-6 and abs(score-optimum)<1.e-9 and diff<1.e-4,
         'archived calibration vs Newton',b,check,grad)
    return dict(logistic_gradient=float(np.abs(grad).max()), objective_gap=float(abs(score-optimum)),
                coefficient_gap=float(diff))


def calibrate(locked):
    pieces = defaultdict(list)
    for r in rows(ROOT/'plan/roles.csv'):
        e,j,m = r['study'], int(r['assignment']), int(r['m'])
        if e not in DEV or m>12:
            continue
        scores = logits(e,check_role(r))
        y = labels(r)['QL'].astype(float)
        cyclic = np.arange(len(y))+(j-1)
        for model in BASE:
            chosen = scores[model][cyclic%14,np.arange(len(y))]
            pieces[model,m].append((e,chosen,y))
    must(len(pieces)==10, 'development grid', pieces.keys())
    estimates, cv, diag = {}, {}, {}
    for (model,m), panel in pieces.items():
        must(Counter(e for e,_,_ in panel)==Counter({e:6 for e in DEV}), 'development counts',model,m)
        term = model+'Cal_'+str(m)
        for held in (None,)+ (DEV if m in (6,12) else ()):
            vals = [(x,y) for e,x,y in panel if e!=held]
            X,Y = [np.concatenate(z) for z in zip(*vals)]
            w = np.concatenate([np.full(len(x),1/(len(vals)*len(x))) for x,y in vals])
            fit = newton(X,Y,w)
            if held is None:
                estimates[term] = fit.tolist()
                if locked is not None:
                    diag[term] = newton(X,Y,w,locked[term])
            else:
                metrics = []
                for e, x, y in panel:
                    if e==held:
                        pred = expit(fit[0]+fit[1]*x)
                        metrics.append((np.square(pred-y).mean(),abs(pred.mean()-y.mean())))
                b,a = np.mean(metrics,axis=0)
                add(cv,(held,model+'Cal',m),dict(brier=b,mae=a))
    ref = ROOT/'results/calibration_cv.csv'
    info = dict(terms=len(estimates),newton=estimates,objective_checks=diag)
    if locked is not None:
        recorded = {}
        for r in rows(ref):
            add(recorded,(r['hold'],r['method'],int(r['m'])),r)
        # The original optimizer uses a different stopping rule.
        info['heldout'] = compare(cv,recorded,'held-out calibration step',2.e-5)
    return info,cv


def replay(arm, locked, cv, freeze=False):
    ext = arm=='external'
    directory = ROOT/('additional' if ext else 'results')
    record, hashes, roles = {}, {}, {}
    targets = set()
    for r in rows(ROOT/arm/'roles.csv'):
        e,j,m,role = r['study'],int(r['assignment']),int(r['m']),r['role']
        if e in DEV:
            continue
        must(e in (EXT if ext else HIST), 'study scope',e)
        who = check_role(r)
        targets.add(e)
        add(roles,(e,j,role,m),True)
        base = logits(e,who)
        outputs = {} if freeze else labels(r)
        for k in (BASE if m>12 else MODELS):
            if k in BASE:
                prediction = expit(base[k])
            else:
                intercept,slope = locked[k+'_'+str(m)]
                prediction = expit(intercept+slope*base[k[:-3]])
            if ext:
                add(hashes,(e,j,role,m,k),digest(prediction,9))
            if not freeze:
                for ep in (outputs if role in CORE else ['QL']):
                    add(record,(e,j,role,m,k,ep),loss(prediction,outputs[ep]))
    must(targets and (ext or set(HIST)==targets),'cohorts',targets)
    for e in targets:
        for j in range(1,13):
            for role, m in zip(CORE,[6,6,12]):
                must((e,j,role,m) in roles,'incomplete assignment',e,j,role,m)
    report = {'studies':sorted(targets),'roles': len(roles)}
    if ext:
        frozen = {}
        for r in rows(ROOT/arm/'predictions.csv'):
            if r['model'] in MODELS:
                k=(r['study'],int(r['assignment']),r['role'],int(r['m']),r['model'])
                add(frozen,k,r['sha256'])
        keys_match(hashes,frozen,'external probability fingerprints')
        for key,h in hashes.items():
            must(h==frozen[key], 'prediction fingerprint',key)
        report['digests']=len(frozen)
    if freeze:
        return report
    expected = {}
    for r in rows(directory/'scores.csv'):
        if r['model'] in MODELS:
            k=(r['study'],int(r['assignment']),r['role'],int(r['m']),r['model'],r['endpoint'])
            add(expected,k,r)
    report['scores'] = compare(record,expected,arm+' scores')
    report.update(derived(record, directory, cv))
    if not ext:
        report['substitutions'] = check_swaps(record,directory)
    return report


def check_swaps(record,directory):
    computed, recorded = {}, {}
    for e in A54[:2]:
        for position in range(-1,18):
            d = {}
            for role, size in zip(CORE,(6,6,12)):
                affected = (position>=0 and (position<6 or role=='full' or
                            (role=='A' and position<12) or (role=='B' and position>=12)))
                tag = f'swap{position}{role}' if affected else role
                a,b = [record[e,1,tag,size,m,'QL'] for m in ('MainCal','GeneCal')]
                d[role] = np.array([a[k]-b[k] for k in ('brier','mae')])
            half = (d['A']+d['B'])/2
            full = d['full']
            add(computed,(e,position),dict(db6=half[0], da6=half[1], db12=full[0], da12=full[1],
                                           switch=int(verdict(*half)*verdict(*full)==-1)))
    for r in rows(directory/'substitutions.csv'):
        add(recorded,(r['study'],int(r['position'])),r)
    return compare(computed,recorded,'substitutions')


def verdict(b,a):
    if min(b,a)>EPS:
        return 1
    if max(b,a)<-EPS:
        return -1
    return 0


def derived(record, directory, cv):
    changes, chosen, summaries = {}, {}, {}
    grouped = defaultdict(list)
    for e,j,role,m,model,ep in record:
        if role!='full' or model not in ('Main','MainCal'):
            continue
        ref = model.replace('Main','Gene')
        def delta(name, metric):
            size = 12 if name=='full' else 6
            return (record[e,j,name,size,model,ep][metric]-record[e,j,name,size,ref,ep][metric])
        diff = {s:np.array([delta(s,v) for v in ('brier','mae')]) for s in CORE}
        halves = (diff['A']+diff['B'])*.5
        full = diff['full']
        initial,final = verdict(*halves),verdict(*full)
        forward = int(initial==1 and final==-1)
        reverse = int(initial==-1 and final==1)
        d = dict(db6=halves[0],da6=halves[1],db12=full[0],da12=full[1],
                 dbA=diff['A'][0],dbB=diff['B'][0],daA=diff['A'][1],daB=diff['B'][1],
                 forward=forward,reverse=reverse,
                 both_halves=int((forward or reverse) and verdict(*diff['A'])==initial==verdict(*diff['B'])))
        add(changes,(e,j,ep,ref,model),d)
        grouped[e,ep,ref,model].append((j,d))
        if ep=='QL' and model=='MainCal':
            for i, metric in enumerate(('brier','mae')):
                trade = np.mean([cv[h,model,12][metric]-cv[h,ref,12][metric] for h in DEV])
                for rule,value in [('halves',halves[i]),('single_A',diff['A'][i]),
                                   ('single_B',diff['B'][i]),('development',trade)]:
                    selected = model if value< -EPS else ref
                    losses = {name:record[e,j,'full',12,name,ep][metric] for name in [model,ref]}
                    gap = losses[selected]-min(losses.values())
                    add(chosen,(e,j,metric,rule),dict(chosen=selected,regret=gap,wrong=int(gap>EPS)))
    for key, panel in grouped.items():
        for scope in ('first','repeat','disjoint'):
            use = [d for j,d in panel if j==1 or (scope=='repeat' and j<=12) or (scope=='disjoint' and j>12)]
            must(len(use)>0,'empty summary',key,scope)
            avg = {s:np.mean([d[s] for d in use]) for s in ('db6','da6','db12','da12')}
            initial, final = verdict(avg['db6'],avg['da6']), verdict(avg['db12'],avg['da12'])
            add(summaries,key+(scope,),dict(N=len(use),**avg,avg_forward=int(initial==1 and final==-1),
                avg_reverse=int(initial==-1 and final==1), **{s:sum(d[s] for d in use) for s in ('forward','reverse','both_halves')}))
    out = {}
    for data,name,fields in [(changes,'contrasts','study assignment endpoint reference model'),
                             (summaries,'summary','study endpoint reference model scope'),
                             (chosen,'decisions','study assignment loss rule')]:
        expected = {}
        for r in rows(directory/(name+'.csv')):
            if 'model' in r and r['model'] not in ('Main','MainCal'):
                continue
            k = tuple(int(r[f]) if f=='assignment' else r[f] for f in fields.split())
            add(expected,k,r)
        out[name] = compare(data,expected,name)
    return out


def checked_inputs(arm):
    archived = {r['file']:r['digest'] for r in rows(V57/'plan/inputs.csv') if r['study']=='archive'}
    for path in (B/'payload/frozen_source.npz',V55/'results/parameters.csv'):
        must(hashlib.sha256(path.read_bytes()).hexdigest()==archived[path.name], 'frozen parameter bytes',path)
    out = {}
    for r in rows(ROOT/arm/'inputs.csv'):
        e = r['study']
        if e in DEV:
            mask = B/f'exclude{e}.txt'
        elif e in A57:
            mask = V57/f'private/new/exclude{e}.txt'
        elif e in HIST:
            mask = (V54 if e in A54 else V55)/f'exclude{e}.txt'
        else:
            mask = files(e)/f'exclude{e}.txt'
        must(dims(e)[0]==int(r['N']),e,'sample count')
        for item in ('bin','cfg','mask'):
            path = mask if item=='mask' else files(e)/(e+'.'+item)
            must(hashlib.sha256(path.read_bytes()).hexdigest()==r[item], 'input bytes',path)
        add(out,e,int(r['N']))
    if arm=='plan':
        must(set(out)==set(DEV+HIST),'historical inputs')
    else:
        expected_grid(arm)
        for r in rows(ROOT/arm/'lock.csv'):
            must(hashlib.sha256((ROOT/r['file']).read_bytes()).hexdigest()==r['digest'], r['file'])
    return out


def check_partial():
    sets = defaultdict(list)
    covered = Counter()
    for r in rows(ROOT/'plan/roles.csv'):
        e,j,m = r['study'],int(r['assignment']),int(r['m'])
        who = check_role(r)
        if e not in DEV or m>12:
            continue
        if not (ROOT/'private'/(r['target']+'.bin')).is_file():
            continue
        item = logits(e,who)
        y = labels(r)['QL'].astype(float)
        index = np.arange(len(y))
        for model, bx in item.items():
            sets[model,m].append((bx[(index+j-1)%14,index],y))
        covered[e]+=1
    for panels in sets.values():
        x,y = [np.concatenate(x) for x in zip(*panels)]
        w = np.concatenate([np.full(len(t),1/(len(t)*len(panels))) for t,_ in panels])
        estimate = newton(x,y,w)
        newton(x,y,w,estimate)
    return dict(available_development_fits=dict(covered), solver_tests=len(sets))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('stage',choices=['preflight','calibration','historical','lock','external','all'])
    cli.add_argument('--report',type=Path,help='Optional JSON output path. Nothing is written by default.')
    args = cli.parse_args()
    stage = args.stage
    results = {'stage':stage,'pinned_inputs':checked_inputs('plan')}
    if stage in ['preflight','historical','all']:
        results['V57'] = preflight()
    if stage=='preflight':
        results['partial'] = check_partial()
    if stage not in ('preflight','lock'):
        path = ROOT/'results/coefficients.json'
        if stage=='calibration' and not path.exists():
            locked = None
        else:
            locked = json.loads(path.read_text(encoding='utf8'))
        results['calibration'],cv = calibrate(locked)
        if stage in ('historical','all'):
            results['historical'] = replay('plan',locked,cv)
    if stage in ('lock','external','all'):
        results['pinned_external'] = checked_inputs('external')
        if stage=='lock':
            locked = json.loads((ROOT/'results/coefficients.json').read_text())
            cv = {}
        results['external'] = replay('external',locked,cv,freeze=(stage=='lock'))
    text = json.dumps(results,sort_keys=True,allow_nan=False,indent=2)
    if args.report:
        args.report.write_text(text+'\n',encoding='utf8',newline='\n')
    print(text)


if __name__=='__main__':
    main()

