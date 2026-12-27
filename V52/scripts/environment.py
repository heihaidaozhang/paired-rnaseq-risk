"""Check runtime versions. Optionally build a fresh bundle-local R library.
No packages are installed unless --install is explicitly provided.
"""
from pathlib import Path as P
import sys,os,urllib.request,subprocess,csv,hashlib,argparse,shutil,platform
from importlib.metadata import version
def sha(p):return hashlib.sha256(P(p).read_bytes()).hexdigest()
def sources(cache):
 with P('payload/R_sources.csv').open(encoding='utf8') as src:d={r['package']:r for r in csv.DictReader(src)}
 assert set(d)=={'lattice','locfit','statmod','edgeR','limma'}
 base=P('work/rsrc');base.mkdir(parents=True,exist_ok=True)
 for pkg in ['lattice','statmod','locfit','limma','edgeR']:
    x=d[pkg]
    name=pkg+'_'+x['version']+'.tar.gz'
    p=base/name;url=x['url']
    assert '/' not in name and '\\' not in name
    assert url.startswith(('https://cran.r-project.org/','https://bioconductor.org/')) and url.endswith('/'+name)
    if not p.is_file():
        if cache:shutil.copyfile(P(cache)/name,p)
        else:
            attempts=[url]
            if pkg in ('lattice','statmod','locfit'):
                attempts+=['https://cran.r-project.org/src/contrib/Archive/'+pkg+'/'+name,'https://cran.r-project.org/src/contrib/'+name]
            for u in dict.fromkeys(attempts):
                try:
                    with urllib.request.urlopen(u,timeout=120) as r:data=r.read(20000000)
                    assert hashlib.sha256(data).hexdigest()==x['sha256'],name
                    p.write_bytes(data);break
                except OSError as er:print('Download failed',u,er,flush=True)
    if not p.exists() or sha(p)!=x['sha256']:raise ValueError('Missing or modified R source archive '+name)
    yield pkg,p
def build(cache):
 files=list(sources(cache))
 root=P('lib')
 if root.exists() and any(root.iterdir()):raise SystemExit('Use --install only in a new copy with an empty lib/.')
 root.mkdir(exist_ok=True)
 env=dict(os.environ)
 env['R_LIBS_USER']=str(root.resolve())
 for pkg,src in files:
    print('Installing checked source',src,flush=True)
    subprocess.run(['R','CMD','INSTALL','--library=lib',str(src)],env=env,check=True)
if __name__=='__main__':
 args=argparse.ArgumentParser()
 args.add_argument('--install',action='store_true',help='Compile pinned sources into lib/. A compiler and R development tools are required.')
 args.add_argument('--r-source-cache',help='Optional directory with the five versioned source archives')
 args.add_argument('--python-only',action='store_true',help='Only check the Python environment')
 opt=args.parse_args()
 if not __debug__ or sys.byteorder!='little' or sys.maxsize<2**32:raise SystemExit('Use 64-bit little-endian Python with assertions enabled.')
 print('Python',platform.python_version(),platform.system())
 for line in P("requirements.txt").read_text(encoding="utf8").splitlines():
    if not line.strip() or line.strip().startswith('#'):continue
    k,v=line.split('==');print(k,version(k));assert version(k)==v,(k,v)
 if opt.install:build(opt.r_source_cache)
 if not opt.python_only:
    subprocess.run(['Rscript','--vanilla','scripts/verify_environment.R']+(['--local'] if opt.install else []),check=True)
