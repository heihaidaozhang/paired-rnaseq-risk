"""Rebuild PSORT and ObePso-S baseline inputs only. No endpoints or model scores."""
from pathlib import Path as P
import collections,csv,gzip,hashlib,http.client,os,re,sys,time,urllib.request
import numpy as np
HERE=P(__file__).resolve().parent
OUT=HERE/'inputs';CACHE=HERE/'cache'
local=HERE.parent/'upstream/V57/upstream/V55'
V55=P(os.environ.get('V55',local if local.is_dir() else HERE.parents[1]/'Panel冻结验证V55')).resolve()
CODES={'145091':'Skin_raw_counts_d.txt','145092':'Skin_raw_counts_r.txt','287022':'GSE287022_raw_counts_per_gene.csv.gz'}
def sha(p):
    with p.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()
def get(r):
    p=CACHE/r['name']
    size=int(r['bytes'])
    if not p.exists():
        tmp=p.with_suffix(p.suffix+'.partial')
        errors=0
        while not tmp.exists() or tmp.stat().st_size<size:
            pos=tmp.stat().st_size if tmp.exists() else 0
            try:
                req=urllib.request.Request(r['url'],headers={'Accept-Encoding':'identity'})
                if size>50000000 or pos:req.add_header('Range',f'bytes={pos}-{size-1}')
                with urllib.request.urlopen(req,timeout=120) as response:
                    if response.status==206:
                        assert response.headers['Content-Range']==f'bytes {pos}-{size-1}/{size}'
                    elif response.status==200:pos=0
                    else:raise OSError(response.status)
                    with tmp.open('ab' if pos else 'wb') as f:
                        while block:=response.read(65536):f.write(block)
                if tmp.stat().st_size<size:raise OSError('Interrupted transfer')
            except (OSError,http.client.HTTPException):
                errors=0 if tmp.exists() and tmp.stat().st_size>pos else errors+1
                if errors>=8:raise
                time.sleep(min(2**errors,20))
        assert tmp.stat().st_size==size and sha(tmp)==r['sha256'],tmp
        tmp.replace(p)
    assert p.stat().st_size==size and sha(p)==r['sha256'],p
def psort():
    with (CACHE/'mtab.tsv').open(encoding='utf-8-sig') as stream:
        table=csv.DictReader(stream,delimiter='\t')
        matched=collections.defaultdict(dict)
        headers=collections.defaultdict(set)
        for r in table:
            file=r['Derived Array Data File']
            if not file.startswith('Skin_raw_'):continue
            name=r['Source Name']; subject=r['Characteristics[individual]']
            assert name==r['Assay Name']==r['Extract Name'] and name.split('-')[0]==subject
            assert name not in headers[file]
            headers[file].add(name)
            if r['Factor Value[time]']!='0':continue
            lesion={'Lesional Skin':True,'Nonlesional Skin':False}[r['Characteristics[organism part]']]
            key=(file,int(subject));assert lesion not in matched[key]
            matched[key][lesion]=name
    assert all(len(pair)==2 for pair in matched.values())
    assert len({k[1] for k in matched})==len(matched)==139
    out={}
    for code,n in [('145091',82),('145092',57)]:
        filename=CODES[code]
        keys=sorted(k for k in matched if k[0]==filename)
        assert len(keys)==n
        assert sum(matched[k][1].endswith('-0006') and matched[k][0].endswith('-0005') for k in keys)==1
        out[code]=(headers[filename],[matched[k][b] for b in (True,False) for k in keys])
    return out
def fat():
    text=(CACHE/'I287022.txt').read_text(encoding='utf8')
    matched=collections.defaultdict(dict)
    headers=set()
    for item in text.split('^SAMPLE = ')[1:]:
        ch=dict(re.findall(r'^!Sample_characteristics_ch1 = ([^:]+): (.*)',item,re.M))
        assert '!Sample_characteristics_ch1 = tissue: Fat\n' in item
        title=re.search(r'^!Sample_title = (\d+)F$',item,re.M)[1]
        sample=re.search(r'^!Sample_description = (sam\d+)$',item,re.M)[1]
        assert sample=='sam'+title and sample not in headers
        headers.add(sample)
        if ch['timepoint']!='Baseline':continue
        assert ch['condition']=='Psoriasis'
        assert ch['tissue']==re.search(r'^!Sample_source_name_ch1 = (.*)',item,re.M)[1]
        lesion={'Lesional':True,'Non-Lesional':False}[ch['tissue']]
        key=int(ch['subjectid']);assert lesion not in matched[key]
        matched[key][lesion]=sample
    assert len(headers)==241 and len(matched)==69
    keys=sorted(k for k,v in matched.items() if len(v)==2)
    assert len(keys)==57 and all(True in v for v in matched.values())
    return headers,[matched[k][b] for b in (True,False) for k in keys]
def matrix(code,mp):
    cat=code=='287022'
    headers,cols= fat() if cat else psort()[code]
    path=CACHE/CODES[code]
    rows=[];genes=set();labels=[]
    with (gzip.open(path,'rt',encoding='utf8') if cat else path.open(encoding='utf8')) as stream:
        table=csv.reader(stream,delimiter=',' if cat else '\t')
        head=next(table)
        if cat:assert head[0]==''
        else:head=['']+head
        extra={'3A','3B','4A','4B'} if code=='145092' else set()
        assert len(head)==len(headers)+len(extra)+1 and set(head[1:])==headers|extra
        assert len(set(cols))==len(cols) and set(cols)<=headers and not (extra & headers)
        idx=[head.index(k) for k in cols]
        for r in table:
            assert len(r)==len(head) and r[0] and r[0] not in genes
            genes.add(r[0]);labels.append(mp.get(r[0].split('.')[0],''))
            rows.append([int(r[i]) if cat else float(r[i]) for i in idx])
    counts=np.asarray(rows,dtype='<i8' if cat else '<f8').T
    assert np.isfinite(counts).all() and counts.min()>=0 and counts.max()<2**31
    assert (counts.sum(axis=1)>0).all() and len({v.tobytes() for v in counts})==len(cols)
    if cat:assert len(genes)==57905
    else:assert np.any(counts!=np.rint(counts))
    return np.ascontiguousarray(counts,dtype='<i4' if cat else '<f8'),np.asarray(labels,dtype='U')
def main(codes):
    if not __debug__:raise RuntimeError('Use Python with assertions enabled.')
    assert set(codes)<=set(CODES)
    CACHE.mkdir(exist_ok=True);OUT.mkdir(exist_ok=True)
    with (HERE/'sources.csv').open(encoding='utf8') as stream:
        for row in csv.DictReader(stream):
            if set(codes)&set(row['codes'].split()):get(row)
    symbol=V55/'geo55/symbol54.tsv.gz'
    assert sha(symbol)=='9d411ae55745a1f58de4f6974932a41d4a8bf14ab66f0f8df9550dfe348c0df3'
    with gzip.open(symbol,'rt') as stream:mp=dict(csv.reader(stream,delimiter='\t'))
    base=V55/'base52'
    assert sha(base/'random43.txt')=='af4384929c11df17d1c42d6185125d57e955fafe343f82c7c6c43e5af93498dc'.lower()
    assert sha(base/'frozen/v51/markers43.py')=='57e685453e37bef22b141656a6e5de42fc1956749be2c8e7857904c9a310d349'
    sys.path.insert(0,str(base/'frozen/v51'))
    from markers43 import markerindex
    for code in codes:
        count,names=matrix(code,mp)
        n=count.shape[0]//2;d=len(names)
        original=P.cwd()
        try:
            os.chdir(base);mask=markerindex(names)[1]
        finally:os.chdir(original)
        assert len(mask)>0
        count.tofile(OUT/f'{code}.bin')
        np.save(OUT/f'{code}.npy',names)
        (OUT/f'{code}.cfg').write_bytes(f'{code} 1 {n} {d} {d} 1\n'.encode())
        (OUT/f'exclude{code}.txt').write_bytes(''.join(f'{i+1}\r\n' for i in mask).encode('ascii'))
        print(code,n,d,count.dtype,len(mask),flush=True)
    if (HERE/'inputs.sha256').exists():
        for line in (HERE/'inputs.sha256').read_text(encoding='ascii').splitlines():
            h,f=line.split('  ')
            if any(k in f for k in codes):assert sha(OUT/f)==h,f
if __name__=='__main__':main(sys.argv[1:] or list(CODES))

