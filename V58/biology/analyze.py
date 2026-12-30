"""V58 exploratory paired expression audit. Read prepared V57 inputs only, never forecasts or outcome labels."""
import argparse
import csv
import hashlib
import itertools
import os
import re
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
# Fixed in V56 technical/markers.py. The full 14-gene predictor list is from V55 code/model.py.
E = 'IL36G DEFB4A S100A7 S100A8 S100A9 PI3'.split()
P = 'TYRP1 PMEL DCT TYR MLANA'.split()
REF = 'RPLP0 RPL13A RPS18 PPIA TBP HPRT1 GUSB YWHAZ'.split()
MODEL = 'IL17A IL17F IL19 IL36G DEFB4A CXCL1 CXCL2 CXCL8 CCL20 LCN2 PI3 S100A7 S100A8 S100A9'.split()
HS = ['151243', '155176', '249027', '213761']
EXPECTED = {
    '197056': 37, '268958': 35, '157194': 54, '330551': 19, '193309': 27, '311770': 24,
    '151243': 20, '155176': 20, '249027': 15, '213761': 14, '147704': 24, '300278': 24}
META = {
    '155176':'da729c4404244ee1125da63472f0b3ec5f3a38af5c9cce0194abae97b042036b',
    '213761':'c0bb3f5c574cbbe277eac2c8c5d74c1a6867bc0e42a51a0f17b58d0e79e5239d'}
B, THIN, TOTAL = 10000, 128, 1500000


def check(path, expected):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError(f'Changed input {path}')
    return path


def write(folder, name, rows):
    with (folder/name).open('w', encoding='utf-8', newline='') as f:
        table = csv.DictWriter(f, list(rows[0]), lineterminator='\n')
        table.writeheader()
        for r in rows:
            table.writerow({k: f'{v:.9g}' if isinstance(v, (float, np.floating)) else v for k, v in r.items()})


def metadata(e, v55, v57):
    """Follow geo55/prepare.py or frozen_importers/prepare.py order. No individual fields exported."""
    if e == '155176':
        path = v55/'geo55/I155176.txt'
    else:
        path = v57/'frozen_importers/cache/I213761.txt'
        if not path.exists():
            path = v57/'search/cache/I213761.txt'
    records = defaultdict(dict)
    for item in check(path, META[e]).read_text(encoding='utf8').split('^SAMPLE = ')[1:]:
        title = re.search('!Sample_title = (.*)', item)[1]
        fields = dict(re.findall(r'^!Sample_characteristics_ch1 = ([^:]+): (.*)', item, re.M))
        if e == '155176':
            m = re.fullmatch(r'(\d+)_(Lesional|Nonlesional)_(PRE|TxNaive)', title)
            if not m:
                continue
            key, side = int(m[1]), m[2][0]
            marks = dict(design=m[3], batch=fields['batch'])
        else:
            if fields['visit'] != 'V1':
                continue
            key, side = int(fields['subject']), fields['site'][0]
            marks = dict(Hurley=fields['hurley stage'])
        assert side not in records[key]
        records[key][side] = marks
    pairs = [r for _, r in sorted(records.items()) if set(r) == {'L', 'N'}]
    assert len(pairs) == EXPECTED[e] and all(r['L'] == r['N'] for r in pairs)
    for key in pairs[0]['L']:
        lab = np.array([r['L'][key] for r in pairs])
        for level in np.unique(lab):
            yield key, level, lab == level


def mean_ci(x, draws):
    vals = x[draws].mean(1)
    return x.mean(), *np.quantile(vals, [.025, .975])


def sample_depth(x, depth, rng):
    """Pool non-panel rows into one category, then sample native count units without replacement."""
    assert depth.min() >= TOTAL
    thin = []
    for row, total in zip(x, depth):
        sizes = np.append(row, total - row.sum()).astype('int64')
        out = rng.multivariate_hypergeometric(sizes, TOTAL, size=THIN, method='marginals')
        assert (out.sum(1) == TOTAL).all()
        thin.append(np.log2(out[:, :-1]*(1e6/TOTAL)+.5).mean(axis=1))
    val = np.stack(thin)
    n = len(depth)//2
    return val[:n] - val[n:]


def run(v57, v54, v55, folder):
    if not __debug__:
        raise RuntimeError('Enable Python assertions')
    folder.mkdir(exist_ok=True, parents=True)
    pins = {}
    for name in ('plan', 'external'):
        with (v57/name/'inputs.csv').open(encoding='utf8') as f:
            for row in csv.DictReader(f):
                pins[row['study'], row['file']] = row['digest']
    source = np.load(check(v55/'base52/payload/frozen_source.npz', pins['archive', 'frozen_source.npz']))
    roots, idx, mask = {}, {}, set(E+P+REF+MODEL)
    for e in EXPECTED:
        base = (v54 if e in ('197056', '268958', '157194') else v55)/'geo54/inputs'
        if e in ('213761', '249027', '147704', '300278'):
            base = v57/'frozen_importers/inputs'
        roots[e] = base
        for suffix in ('.bin', '.cfg', '.npy'):
            check(base/(e+suffix), pins[e, e+suffix])
        labels = np.load(base/(e+'.npy')).tolist()
        counts = Counter(labels)
        idx[e] = {symbol: i for i, symbol in enumerate(labels) if symbol and counts[symbol] == 1}
        assert set(P+E+REF) <= idx[e].keys()
    common = sorted(set.intersection(*(set(ix) for ix in idx.values())))
    gene_set = set(common)-mask
    original = [(g, sign) for g, sign, unique in zip(source['symbol'], source['sg'], source['unique'])
                if unique and g in gene_set]
    shared = [g for g, sign in original]
    direction = np.array([s for _, s in original])
    assert len(set(shared)) == len(shared) and set(direction) == {-1, 1}
    studies, strata, allhs, genes = [], [], {}, []
    for e, n in EXPECTED.items():
        a, _, m, d, *_ = map(int, (roots[e]/(e+'.cfg')).read_text().split())
        assert str(a) == e and m == n
        x = np.fromfile(roots[e]/(e+'.bin'), '<i4').reshape(2*n, d)
        assert x.min() >= 0
        cols = lambda names: [idx[e][g] for g in names]
        dep = x.sum(axis=1, dtype=np.int64)
        common_dep = x[:, cols(common)].sum(1, dtype=np.int64)
        def expr(names, denom=dep):
            return np.log2(x[:, cols(names)]*1e6/denom[:, None]+.5)
        def delta(z):
            return z[:n]-z[n:]
        module = expr(E)
        diff = delta(module)
        epi = diff.mean(1)
        pigment = delta(expr(P)).mean(1)
        hk = delta(np.median(expr(REF), axis=1))
        common_epi = delta(expr(E, common_dep)).mean(1)
        rng = np.random.default_rng(581000+int(e))
        draws = rng.integers(n, size=(B, n))
        thin = sample_depth(x[:, cols(E)], dep, np.random.default_rng(582000+int(e)))
        # Descriptive fraction of direction matches across genes, ties count half. No significance testing.
        aligned = delta(expr(shared, common_dep))*direction
        def agreement(effect):
            return .5+.5*np.sign(effect*direction).mean(1)
        agree = .5+.5*np.sign(aligned).mean(1)
        conventional = delta(expr(shared))
        detected = (aligned>0).sum(1)/(aligned!=0).sum(1)
        pair_depth_gap = np.abs(delta(np.log2(dep)))
        keep = np.argsort(pair_depth_gap, kind='stable')[:n-n//4]
        scores = dict(epidermal=epi, pigment=pigment, reference_adjusted=epi-hk,
                      common=common_epi, thinned=thin.mean(1), agreement=agree,
                      agreement_native=agreement(conventional), agreement_detected=detected,
                      agreement_anchored=agreement(conventional-hk[:,None]),
                      lesion=module[:n].mean(1), comparator=module[n:].mean(1))
        loo = (diff.sum(1, keepdims=True)-diff)/(len(E)-1)
        row = dict(study=e, pairs=n, native_rows=d, shared_symbols=len(common), direction_genes=len(shared),
                   median_L_total=np.median(dep[:n]), median_C_total=np.median(dep[n:]),
                   median_abs_log2_total_ratio=np.median(pair_depth_gap),
                   positive=int((epi > 0).sum()), median=np.median(epi), q25=np.quantile(epi,.25),
                   q75=np.quantile(epi,.75), balance_n=len(keep), balanced=epi[keep].mean(),
                   leave_gene_min=loo.mean(0).min(), leave_gene_max=loo.mean(0).max(),
                   leave_pair_min=(epi.sum()-epi.max())/(n-1), leave_pair_max=(epi.sum()-epi.min())/(n-1),
                   thinning_run_sd=thin.mean(0).std(ddof=1))
        for key, values in scores.items():
            row[key], row[key+'_lo'], row[key+'_hi'] = mean_ci(values, draws)
        studies.append(row)
        if e in HS:
            allhs[e] = (scores, diff, keep)
            for i, gene in enumerate(E):
                ave, low, high = mean_ci(diff[:,i], draws)
                genes.append(dict(study=e, gene=gene, mean=ave, lo=low, hi=high))
        if e in META:
            for key, level, subset in metadata(e, v55, v57):
                strata.append(dict(study=e, field=key, level=level, n=int(subset.sum()),
                                   mean=epi[subset].mean(), median=np.median(epi[subset]),
                                   direction_fraction=agree[subset].mean()))

    contrasts = []
    for first, second in itertools.combinations(HS, 2):
        f, x, a = allhs[first]
        g, y, b = allhs[second]
        rng = np.random.default_rng(583000+int(first)*1000000+int(second))
        i, j = (rng.integers(len(z), size=(B, len(z))) for z in (x, y))
        # Compare complementary sensitivity summaries. Participants resampled independently in each series.
        diff = x.mean(0)-y.mean(0)
        gene_loo = (diff.sum()-diff)/(len(E)-1)
        pair_loo = np.concatenate([
            (f['epidermal'].sum()-f['epidermal'])/(len(x)-1)-g['epidermal'].mean(),
            f['epidermal'].mean()-(g['epidermal'].sum()-g['epidermal'])/(len(y)-1)])
        row = dict(first=first, second=second, genes_larger=int((diff>0).sum()),
                   omit_gene_min=gene_loo.min(), omit_gene_max=gene_loo.max(),
                   omit_pair_min=pair_loo.min(), omit_pair_max=pair_loo.max(),
                   balanced=f['epidermal'][a].mean()-g['epidermal'][b].mean())
        for key in f:
            boot = f[key][i].mean(1)-g[key][j].mean(1)
            row[key] = f[key].mean()-g[key].mean()
            row[key+'_lo'], row[key+'_hi'] = np.quantile(boot, [.025,.975])
        assert abs(row['epidermal'] - (row['lesion']-row['comparator'])) < 1e-10
        contrasts.append(row)
    for name, rows in [('series', studies), ('hs_differences', contrasts), ('hs_genes', genes), ('hs_strata', strata)]:
        write(folder, name+'.csv', rows)
    print('Paired observations:', sum(EXPECTED.values()), 'shared symbols:', len(common), 'direction genes:', len(shared))


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    default = HERE.parent/'upstream/V57'
    if not default.is_dir():
        default = HERE.parents[1]/'Panel验证规模V57'
    p.add_argument('--v57', type=Path, default=Path(os.getenv('V57', default)))
    p.add_argument('--v54', type=Path)
    p.add_argument('--v55', type=Path)
    p.add_argument('--out', type=Path, default=HERE/'tables')
    args = p.parse_args()
    def folder(version, override, fallback):
        if override is not None:
            return override
        if version in os.environ:
            return Path(os.environ[version])
        public = args.v57/'upstream'/version
        return public if public.is_dir() else HERE.parents[1]/fallback
    run(args.v57, folder('V54', args.v54, 'Panel信息成本V54'),
        folder('V55', args.v55, 'Panel冻结验证V55'), args.out)

