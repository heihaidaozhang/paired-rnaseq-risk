"""Environment adapter for the locked assignment audit. Invoke from the review bundle root.
The frozen R script always puts ./lib first. Explicit copies avoid non-ASCII R_LIBS paths on Windows.
"""
from pathlib import Path as P
import shutil,subprocess,sys,hashlib
def local():
 dest=P('work/panels/lib')
 dest.mkdir(parents=True,exist_ok=True)
 for name in ('edgeR','limma','statmod','lattice','locfit'):
    src=P('lib')/name
    if not src.exists():continue
    root=dest/name
    if not root.exists():shutil.copytree(src,root)
    for f in src.rglob('*'):
       if f.is_file():assert (root/f.relative_to(src)).read_bytes()==f.read_bytes()
 subprocess.run(['Rscript','--vanilla','../../scripts/verify_environment.R'],cwd='work/panels',check=True)
if __name__=='__main__':
 if sys.argv[1:2]==['run']:local()
 raise SystemExit(subprocess.run([sys.executable,'scripts/panel_engine.py']+sys.argv[1:]).returncode)
