"""V57: rebuild public paired input counts without fitting or scoring any model."""
import os,sys,re,csv,hashlib,time,gzip,urllib.request,zipfile,collections
from pathlib import Path as P
import xml.etree.ElementTree as ET
import numpy as np
ROOT=P(__file__).resolve().parent
CACHE=ROOT/'cache'
OUT=ROOT/'inputs'
V55=P(os.getenv('V55',str(ROOT.parents[1]/'Panel冻结验证V55'))).resolve()
ALL=['249027','213761','147704','300278']
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def acquire(r):
    p=CACHE/r['name']
    if not p.exists():
        CACHE.mkdir(exist_ok=True,parents=True)
        for i in range(4):
            try:
                with urllib.request.urlopen(r['url'],timeout=150) as stream:data=stream.read()
                assert len(data)==int(r['bytes']) and hashlib.sha256(data).hexdigest()==r['sha256'],r['name']
                p.write_bytes(data)
                time.sleep(.55)
                break
            except OSError:
                if i==3:raise
                time.sleep(2**i)
    assert sha(p)==r['sha256'],p
def paired(e):
    raw=(CACHE/('I'+e+'.txt')).read_text(encoding='utf8')
    samples=raw.split('^SAMPLE = ')[1:]
    assert len(samples)=={'249027':30,'213761':59,'147704':51,'300278':64}[e]
    m=collections.defaultdict(dict);headers=set()
    for r in samples:
        gm=r.splitlines()[0].strip()
        title=re.search(r'^!Sample_title = (.*)',r,re.M)[1]
        ch=dict(re.findall(r'^!Sample_characteristics_ch1 = ([^:]+): (.*)',r,re.M))
        ch['gpl']=re.search(r'^!Sample_platform_id = (.*)',r,re.M)[1]
        if e=='249027':
            person=int(ch['subject id'].split()[-1])
            lesion={'Lesional':True,'Non-Lesional':False}[ch['tissue type']]
            col=title
            assert title==ch['subject id']+' '+ch['tissue type']
        elif e=='213761':
            if ch['visit']!='V1':continue
            person=int(ch['subject'])
            lesion={'LS':True,'NL':False}[ch['site']]
            col=gm
            assert title==str(person)+('_Lesional_V1' if lesion else '_Nonlesional_V1')
        elif e=='147704':
            if ch['tissue']=='normal skin':continue
            person=ch['patient']
            lesion={'lesion':True,'control skin':False}[ch['tissue']]
            col=gm
            assert title==ch['tissue']+' from '+ch['origin']+' KS patient '+person
        else:
            col=title.split('sample ID: ')[1]
            person,suffix=col.rsplit('_',1)
            lesion={'Naevus':True,'Skin':False}[ch['sample type']]
            assert suffix==('L' if lesion else 'P')
        assert lesion not in m[person] and col not in headers
        headers.add(col);m[person][lesion]=col,ch
    if e=='213761':assert sorted(x for x in m if len(m[x])!=2)==[16,25]
    else:assert all(len(a)==2 for a in m.values())
    keys=sorted(x for x in m if len(m[x])==2)
    if e=='300278':
        groups=collections.defaultdict(list)
        for k in keys:groups[k.split('_')[0]].append(k)
        assert len(keys)==32 and sorted(map(len,groups.values()))==[1]*16+[2]*8
        for group in groups.values():
            for field in ['age','gender']:
                assert len({m[k][b][1][field] for k in group for b in (0,1)})==1
        keys=[min(groups[d]) for d in sorted(groups)]
    if e=='147704':
        for field in ['origin','gender','hiv']:
            assert all(m[k][True][1][field]==m[k][False][1][field] for k in keys)
    assert len(keys)=={'249027':15,'213761':14,'147704':24,'300278':24}[e]
    for field in ('gpl','batch'):
        if field in m[keys[0]][True][1]:
            print(e,field,collections.Counter((m[k][True][1][field],m[k][False][1][field]) for k in keys))
    return [m[k][b][0] for b in (True,False) for k in keys]
def workbook():
    """Read dense XLSX rows using only the standard library."""
    f=CACHE/'GSE249027_Rawcounts.xlsx'
    with zipfile.ZipFile(f) as z:
        ns='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
        keys=[''.join(t.itertext()) for t in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        with z.open('xl/worksheets/sheet1.xml') as sheet:
            for _,row in ET.iterparse(sheet):
                if row.tag!=ns+'row':continue
                cols=[]
                for cell in row:
                    v=cell.findtext(ns+'v')
                    cols.append(keys[int(v)] if cell.attrib.get('t')=='s' else v)
                assert len(cols)==32 and None not in cols
                yield cols
                row.clear()
def load(e):
    cols=paired(e)
    if e=='249027':
        src=V55/'geo55/symbol54.tsv.gz'
        assert sha(src)=='9d411ae55745a1f58de4f6974932a41d4a8bf14ab66f0f8df9550dfe348c0df3'
        with gzip.open(src,'rt') as stream:mp=dict(csv.reader(stream,delimiter='\t'))
        data=workbook()
        labels=lambda g:mp.get(g.split('.')[0],'')
    elif e=='300278':
        stream=gzip.open(CACHE/'GSE300278_read_counts.csv.gz','rt',encoding='utf8')
        data=csv.reader(stream)
        labels=lambda g:g
    else:
        with gzip.open(CACHE/'Human.GRCh38.p13.annot.tsv.gz','rt') as s:
            assert s.readline().startswith('GeneID\tSymbol\t')
            mp=dict(r.split('\t',2)[:2] for r in s)
        stream=gzip.open(CACHE/f'GSE{e}_raw_counts_GRCh38.p13_NCBI.tsv.gz','rt')
        data=csv.reader(stream,delimiter='\t')
        labels=lambda g:mp[g]
    h=next(data)
    assert len(h)==len(set(h)) and set(cols)<=set(h)
    idx=[h.index(k) for k in cols]
    genes=[];rows=[]
    missing=[]
    for r in data:
        assert len(r)==len(h)
        if e=='300278' and not all(r[6:]):
            missing.append((r[0].split(';')[0],r[6:].count('')))
            continue
        genes.append(labels(r[0]));rows.append([int(r[i]) for i in idx])
    if e=='300278':assert missing==[('ANK2',64),('114295920',64),('114296102',2)]
    if e!='249027':stream.close()
    counts=np.asarray(rows,dtype=np.int64).T
    assert counts.min()>=0 and counts.max()<2**31 and (counts.sum(1)>0).all()
    assert len(set(row.tobytes() for row in counts))==len(cols)
    d=len(genes);n=len(cols)//2
    print(e,n,d,len(set(genes)),flush=True)
    OUT.mkdir(exist_ok=True)
    np.ascontiguousarray(counts,dtype='<i4').tofile(OUT/(e+'.bin'))
    np.save(OUT/(e+'.npy'),np.array(genes,dtype='U'))
    (OUT/(e+'.cfg')).write_bytes(f'{e} 1 {n} {d} {d} 1\n'.encode())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    ids=sys.argv[1:] or ALL
    assert set(ids)<=set(ALL)
    for r in csv.DictReader((ROOT/'sources.csv').open(encoding='utf8')):
        if any(e in r['name'] for e in ids) or r['name'].startswith('Human.'):acquire(r)
    for e in ids:load(e)
    if (ROOT/'inputs.sha256').exists():
        for line in (ROOT/'inputs.sha256').read_text(encoding='ascii').splitlines():
            h,name=line.split('  ')
            if name.split('.')[0] in ids:assert sha(OUT/name)==h,name
