"""Trace coefficients and count rules to the previous GitHub release.
The default check is entirely local. Add --public to query GitHub separately.
"""
from pathlib import Path
import argparse,csv,json,hashlib,time,urllib.request
from datetime import datetime
root=Path(__file__).resolve().parent
commit='64181f86bdd7540975576c4b6e747354235be037'
repo='heihaidaozhang/paired-rnaseq-risk'
files=('extract51.py','budget51.py','refit51.R','analysis50.py','jobs51.py','markers43.py','random43.txt','LICENSE')
def sha(x):return hashlib.sha256(x).hexdigest()
def read(name):return (root/name).read_bytes()
def table(name):
    with (root/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def get(url):
    request=urllib.request.Request(url,headers={'User-Agent':'paired-rnaseq-risk/52'})
    with urllib.request.urlopen(request,timeout=60) as f:return f.read()
def verify(public=False):
    [r]=table('payload/public_release.csv')
    assert r['commit']==commit and r['tag']=='v51.0.0'
    assert r['publishedUTC']=='2026-12-19T09:39:21Z'
    assert r['releaseRecord']=='https://api.github.com/repos/'+repo+'/releases/488956302'
    orig=read('payload/tag_v51_manifest.sha256')
    assert r['manifestSHA256']==sha(orig)=='f6afdc0a1159d8e5806a46d9200ab97b6b6ffa9b58bae798e803c2f3cbc0b4f4'
    index=lambda text:{k:v for v,k in (s.split('  ',1) for s in text.decode('utf8').splitlines())}
    ref=index(orig)
    prior=index(read('frozen/v51/manifest.sha256'))
    assert len(ref)==71 and ref.keys()==prior.keys()
    assert {k for k in ref if ref[k]!=prior[k]}=={'README.md','fig51.py'}
    print('Previous release',r['tag'],'recorded publication',r['publishedUTC'])
    print('Commit',commit)
    constant=read('frozen/v51/extract51.py').decode('utf8').splitlines()[41]
    assert constant=='def forecast(z):return expit(-2.9197880475487454+.7340060990725358*z.clip(-12,12)).mean()'
    print('extract51.py, line 42',constant)
    for f in files:assert ref[f]==sha(read('frozen/v51/'+f)),f
    if public:
        obj=json.loads(get(r['releaseRecord']))
        assert obj['tag_name']==r['tag'] and obj['published_at']==r['publishedUTC']
        assert obj['draft'] is False and obj['prerelease'] is False
        url='https://raw.githubusercontent.com/'+repo+'/'+commit+'/'
        assert get(url+'manifest.sha256')==orig
        for f in files:
            time.sleep(1)
            assert get(url+f)==read('frozen/v51/'+f),f
        print('GitHub release record, manifest and 8 files verified at the recorded commit.')
    print('Local comparison: 69 of 71 manifest entries, all seven analytical files and the licence agree.')
    print('Publication of the earlier code does not date or register the later validation protocol.')
if __name__=='__main__':
    if not __debug__:raise SystemExit('Do not disable assertions.')
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--public',action='store_true',help='Also read the release and files directly from public GitHub.')
    verify(p.parse_args().public)
