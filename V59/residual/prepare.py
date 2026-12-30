"""Rebuild paired on-treatment skin inputs from GSE132195. No endpoints or model scores."""
from pathlib import Path as P
import collections,re,csv,gzip,hashlib,http.client,os,sys,time,urllib.request
import numpy as np
HERE=P(__file__).resolve().parent
OUT=HERE/'inputs';CACHE=HERE/'cache'
local=HERE.parent/'upstream/V58/upstream/V57/upstream/V55'
V55=P(os.environ.get('V55',local if local.is_dir() else HERE.parents[1]/'Panel冻结验证V55')).resolve()
CODE='132195'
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
def paired():
    series=(CACHE/'S132195.txt').read_text(encoding='utf8')
    assert 'PRJNA546294' in series and '31715177' in series
    samples=(CACHE/'I132195.txt').read_text(encoding='utf8')
    by=collections.defaultdict(list)
    labels=set()
    for item in samples.split('^SAMPLE = ')[1:]:
        gsm=item.splitlines()[0].strip()
        assert gsm not in labels and '!Sample_platform_id = GPL21290\n' in item
        labels.add(gsm)
        ch=dict(re.findall(r'^!Sample_characteristics_ch1 = ([^:]+): (.*)',item,re.M))
        assert ch['tissue']=='Skin'
        site=re.search(r'^!Sample_description = (.*)',item,re.M)[1]
        by[int(ch['subject id'])].append((site,gsm,ch))
    assert len(labels)==93 and set(re.findall(r'!Series_sample_id = (GSM\d+)',series))==labels
    assert len(by)==49
    drugs={'ADA_Les':'1','UST_Les':'2','SEC_Les':'3'}
    keep=[];groups=collections.Counter()
    for key in sorted(by):
        pair=by[key]
        if len(pair)!=2:continue
        tag=[x for x in pair if x[0] in drugs]
        other=[x for x in pair if x[0]=='NonLes']
        if len(tag)!=1 or len(other)!=1:continue
        (les,ls,a),(ctrl,nl,b)=tag[0],other[0]
        assert a['cohort']==b['cohort']==drugs[les]
        assert a['batch']==b['batch'] and a['response']==b['response']
        keep.append((ls,nl));groups[les]+=1
    assert groups==dict(ADA_Les=9,UST_Les=10,SEC_Les=4)
    columns=[row[i] for i in (0,1) for row in keep]
    assert len(set(columns))==46
    return labels,columns
def matrix():
    labels,cols=paired()
    with gzip.open(CACHE/'Human.GRCh38.p13.annot.tsv.gz','rt',encoding='utf8') as f:
        assert f.readline().startswith('GeneID\tSymbol\t')
        names=dict(line.split('\t',2)[:2] for line in f)
    rows=[];symbols=[];ids=set()
    with gzip.open(CACHE/'NCBI132195.gz','rt',encoding='utf8') as f:
        tab=csv.reader(f,delimiter='\t')
        h=next(tab)
        assert len(h)==94 and set(h[1:])==labels
        idx=[h.index(c) for c in cols]
        for row in tab:
            assert len(row)==94 and row[0] not in ids
            ids.add(row[0]);symbols.append(names[row[0]])
            rows.append([int(row[k]) for k in idx])
    z=np.asarray(rows,dtype=np.int64).T
    assert z.shape==(46,39376) and z.min()>=0 and z.max()<2**31
    assert (z.sum(1)>0).all() and len({x.tobytes() for x in z})==46
    return np.ascontiguousarray(z,dtype='<i4'),np.asarray(symbols,dtype='U')
def main(codes):
    if not __debug__:raise RuntimeError('Use Python with assertions enabled.')
    assert list(codes)==[CODE]
    CACHE.mkdir(exist_ok=True);OUT.mkdir(exist_ok=True)
    with (HERE/'sources.csv').open(encoding='utf8') as stream:
        for row in csv.DictReader(stream):get(row)
    base=V55/'base52'
    assert sha(base/'random43.txt')=='af4384929c11df17d1c42d6185125d57e955fafe343f82c7c6c43e5af93498dc'.lower()
    assert sha(base/'frozen/v51/markers43.py')=='57e685453e37bef22b141656a6e5de42fc1956749be2c8e7857904c9a310d349'
    sys.path.insert(0,str(base/'frozen/v51'))
    from markers43 import markerindex
    for code in codes:
        count,names=matrix()
        n=count.shape[0]//2;d=len(names)
        assert (n,d)==(23,39376)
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
if __name__=='__main__':main(sys.argv[1:] or ['132195'])

