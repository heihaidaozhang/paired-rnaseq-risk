"""Create/verify a non-overwriting private snapshot. Never export the portal archive."""
from pathlib import Path as P
from zipfile import ZipFile
import hashlib,shutil,datetime,sys
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def seal(paths,out):
    s=''.join(digest(x)+'  '+x.as_posix()+'\n' for x in sorted(set(paths)) if x.is_file())
    assert s
    with P(out).open('x',encoding='utf8',newline='\n') as f:f.write(s)
    print(out,digest(P(out)),len(s.splitlines()))
def check(out,root=P('.')):
    lines=P(out).read_text(encoding='utf8').splitlines()
    for l in lines:
        h,p=l.split('  ',1)
        if digest(root/p)!=h:raise ValueError(p)
    print('verified',len(lines),out)
def stamp():return datetime.datetime.now(datetime.timezone.utc).isoformat()
if __name__=='__main__':
    if not P('plan/V51.sha256').exists():
        src=P('../Panel投稿修订V51/BMC_V51_language/portal')
        shutil.copytree(src,'frozen/portal')
        for p in src.iterdir():assert digest(p)==digest(P('frozen/portal')/p.name)
        for f in ['Manuscript','Additional file 5']:
            with ZipFile('frozen/portal/'+f+'.zip') as z:z.extractall('frozen/'+('source' if f=='Manuscript' else 'v51'))
        P('frozen/UTC.txt').write_text(stamp())
        seal(P('frozen').rglob('*'),'plan/V51.sha256')
    check('plan/V51.sha256')
    check('frozen/v51/manifest.sha256',P('frozen/v51'))
