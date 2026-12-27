"""From a clean directory, run python run.py review or python run.py full."""
import os,sys,hashlib,zipfile,urllib.request
from pathlib import Path as P
os.chdir(P(__file__).resolve().parent)
if not __debug__:raise RuntimeError("Please enable Python assertions")
for key in ['OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS']:os.environ[key]='1'
os.environ['V52']='base52'
sys.path.insert(0,'code')
from analysis import *
import audit,biology,plot,bounds
def base():
    f=P("Paired_RNAseq_V52.zip")
    if not f.exists():
        print('Retrieving immutable reference content by tag and SHA-256')
        data=urllib.request.urlopen("https://raw.githubusercontent.com/heihaidaozhang/paired-rnaseq-risk/v52.0.0/V52-downloads/"+f.name,timeout=240).read()
    else:data=f.read_bytes()
    assert hashlib.sha256(data).hexdigest()=='6738a03900d9010074dec8dd18bf850bc9027c3af93c6634bf9de020dc43ce0c'
    if not f.exists():f.write_bytes(data)
    with zipfile.ZipFile(f) as z:z.extractall(B)
    verify()
def check(bio):
    files=sorted(P('expected').glob('*.csv'))
    assert len(files)==12
    total=0
    for f in files:
        if not bio and f.stem in ('alignment','batches','modules','marker_partition'):continue
        a=pd.read_csv(f);b=pd.read_csv(R/f.name)
        pd.testing.assert_frame_equal(a,b,atol=1e-8,rtol=1e-8,check_dtype=False)
        total+=1
    print('PASS',total,'tables compared to archived results')
if __name__=='__main__':
    mode=sys.argv[1] if len(sys.argv)==2 else 'verify'
    if mode not in ['verify','review','full']:raise SystemExit("Use verify, review or full")
    for l in P('SHA256SUMS.txt').read_text().splitlines():
        s,k=l.split('  ',1)
        assert hashlib.sha256(P(k).read_bytes()).hexdigest()==s,k
    audit.tests()
    if mode!='verify':
        base()
        m=build();evaluate(m);bounds.main();audit.core(m)
        if mode=='full':
            biology.main();plot.main()
        check(mode=='full')
    else:print('PASS package checksum and mathematical checks')