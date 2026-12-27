"""Portable raw route. Hashes match the frozen files. No normalized values or refitting of calibration.
Run only in a fresh copy of the review bundle. See README.md and payload/sources.csv.
"""
from pathlib import Path as P
import os,sys,csv,hashlib,shutil,time,urllib.request,re,subprocess
if not P('payload/sources.csv').exists():raise SystemExit('Start in the extracted V52 review bundle.')
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',LANG='en_US.UTF-8',LC_ALL='en_US.UTF-8')
from pairing import cohorts,targets,series,pairs,read
from check_matrices import titles,rowsxml
from prepare import read_count_matrix,np,pd
from compute import fits
from score import compute,fit,get_list,logistic
from seal import check,stamp
from forecast_table import safe_tables
import atopic,casemix,extension,transfer,collect,secondary,finite
ad=atopic.ad
skin=targets+['306437']+ad
def hashfile(f):
 m=hashlib.sha256()
 with P(f).open('rb') as src:
    for chunk in iter(lambda:src.read(1024*1024),b''):m.update(chunk)
 return m.hexdigest()
def folders():
 for d in ['fit','logs','raw','metadata','geo','source','work','checks','results','ext','replay']:
    P(d).mkdir(exist_ok=True)
def acquire(local=None):
 with P('payload/sources.csv').open(encoding='utf8') as f:data=list(csv.DictReader(f))
 assert len(data)==36
 for row in data:
    p=P(row['file']);h=row['sha256']
    assert row['url'].startswith(('https://www.ncbi.nlm.nih.gov/','https://ftp.ncbi.nlm.nih.gov/')) and not p.is_absolute() and '..' not in p.parts
    if not p.exists():
        candidate=p.with_suffix(p.suffix+'.downloading')
        if local:
            a=P(local)/p
            assert hashfile(a)==h,str(a)
            shutil.copyfile(a,candidate)
        else:
            for j in range(4):
                time.sleep(1+2*j)
                try:
                    req=urllib.request.Request(row['url'],headers={'User-Agent':'paired-rnaseq-risk/52','Cache-Control':'no-cache'})
                    with urllib.request.urlopen(req,timeout=240) as r,candidate.open('wb') as s:
                        shutil.copyfileobj(r,s,length=1024*1024)
                    if hashfile(candidate)==h:break
                    print('GEO file bytes differ. Do not replace with a new revision without review.',str(p))
                    break
                except Exception as exc:print(str(p),str(exc)[:100])
        if not candidate.exists() or hashfile(candidate)!=h:raise ValueError('Missing or changed GEO file: '+str(p))
        candidate.replace(p)
    assert hashfile(p)==h and p.stat().st_size==int(row['bytes']),str(p)
 print(stamp(),'36 public files checked')
def rebuild(e):
 d=P('ext')/(e+'.cfg')
 n,rows=list(map(int,d.read_text().split()))[2:4]
 if e=='154200':
    a=read(e,'geo');u=pd.crosstab(a['patient id'],a.source)
    keys=sorted(u[(u['lesional skin']==1)&(u['non-lesional skin']==1)].index)
    case,control=[a[a.source==c].set_index('patient id').loc[keys] for c in ['lesional skin','non-lesional skin']]
    assert len(keys)==n and case.diagnosis.equals(control.diagnosis)
    v=pd.read_csv('geo/GSE154200_countMat.txt.gz',sep='\t',index_col=0,keep_default_na=False)
    m=v[list(case.title)+list(control.title)].to_numpy().T
 elif e=='306437':
    L,_=titles(e)
    cols=[p[t] for t in (0,1) for p in L]
    f=pd.read_csv('raw/GSE306437_raw_counts.csv.gz',index_col=0,keep_default_na=False)
    m=f[cols].to_numpy().T
 elif e in ad:
    k=atopic.pairing(e)[0]
    m=pd.read_csv(atopic.path(e),sep='\t',index_col=0,keep_default_na=False)[k].to_numpy().T
 elif e=='283313':
    # Independent XML reader. The original openpyxl importer is also included.
    L,_=titles(e);cols=[p[t] for t in (0,1) for p in L]
    it=rowsxml();h=next(it);idx=[h.index(c) for c in cols];assert len(set(idx))==len(idx)
    m=np.array([[float(row[k]) for k in idx] for row in it]).T
 else:
    a,_=pairs(e)
    cols=list(a.col_A)+list(a.col_B)
    _,m,_=read_count_matrix(e,cols)
 assert m.shape==(2*n,rows) and m.min()>=0 and m.max()<2**31 and np.equal(m,np.floor(m)).all(),e
 c=np.ascontiguousarray(m,dtype='<i4');c.tofile(f'ext/{e}.bin')
 if e in skin:
    z=pd.read_csv(f'payload/annotation/{e}.tsv',sep='\t',keep_default_na=False)
    k=np.load('work/map'+e+'.npz')
    assert np.array_equal(k['si']+1,z.origin_position) and np.array_equal(k['ti']+1,z.target_row)
    assert z.resolved_name.is_unique and not z.resolved_name.eq('').any()
    # Retain the complete annotation frozen at assembly. Matched labels are checked separately.
    a=np.load('payload/labels.npz')[e]
    assert len(a)==rows and np.array_equal(a[k['ti']],z.resolved_name.to_numpy())
    np.save(f'work/symbol{e}.npy',a)
 print(stamp(),e,'integer matrix rebuilt',c.shape)
def historical(workers):
 e='154200';fits('hist',e,workers,'both')
 def tab(v):
    assert P('fit/hist154200_'+v+'_both.ok').exists()
    return np.fromfile('fit/hist154200_'+v+'_both.bin').reshape(6,-1)
 d=tab('D');ix,sign=get_list(e,d,.05)
 expect=np.loadtxt('payload/source_list.tsv',skiprows=1,dtype=int)
 assert np.array_equal(expect[:,0],ix+1) and np.array_equal(expect[:,1],sign)
 p=logistic(np.array([tab('P'+str(k))[2,ix]*sign for k in range(14)]))
 z=np.array([tab('Y'+str(k))[:,ix] for k in range(14)])
 y=((z[:,0,:]<=.05)&(z[:,1,:]*sign>0)).astype('uint8')
 old=pd.read_csv('replay/origin.tsv.gz',sep='\t',float_precision='round_trip').to_numpy().T
 assert np.array_equal(y,old[14:]) and np.max(abs(old[:14]-p))<5e-11
 names=pd.read_csv('geo/GSE154200_countMat.txt.gz',usecols=[0],sep='\t',keep_default_na=False).iloc[:,0].astype(str)
 valid=(~names.duplicated(keep=False)&names.ne('')).iloc[ix].to_numpy()
 np.savez_compressed('source/frozen_predictions.npz',p=p,sg=sign.astype('int8'),y=y,unique=valid,ix=ix,symbol=names.iloc[ix].to_numpy(dtype='U'))
 print(stamp(),'source predictions match, maximum numerical difference',np.max(abs(old[:14]-p)),flush=True)
def verify_matrices():
 check('payload/matrices.sha256')
def isolate_replay():
 # Start with the archived historical source only. Never let precomputed target files
 # substitute for a missing output of the raw reconstruction, even if a step is skipped.
 base=P.cwd().resolve()
 replay=base/'replay'
 saved=base/'prefit'
 if saved.exists():
    if not (saved/'.ready').is_file():raise RuntimeError('Incomplete prefit backup. Start from a fresh extraction.')
    return
 assert replay.resolve().parent==base and saved.resolve().parent==base
 if any((base/'fit').glob('*.ok')) or any((base/'results').glob('*.csv')):
    raise RuntimeError('Start raw preparation from a fresh extraction.')
 assert (replay/'origin.tsv.gz').is_file()
 others=sorted(f for f in replay.iterdir() if f.name!='origin.tsv.gz')
 assert others and all(f.is_file() and f.resolve().parent==replay for f in others)
 saved.mkdir()
 for f in others:f.rename(saved/f.name)
 (saved/'.ready').write_text(stamp()+'\n',encoding='utf8')
 print(stamp(),'Reserved original target replay files',len(others),flush=True)
def prepare(local=None):
 isolate_replay()
 acquire(local)
 for e in ['154200']+series+['306437']+ad:rebuild(e)
 verify_matrices()
def fitall(workers,stages):
 from replay import ancillary
 for f in ancillary:
    if (P('expected')/f).exists():shutil.copyfile(P('expected')/f,P('results')/f)
 verify_matrices()
 if 'source' in stages:historical(workers)
 if 'skin' in stages:
    for e in skin:fits('bridge',e,workers,'q')
    # Re-extract the evaluation inputs from these raw fits in this working copy only.
    collect.targets2()
    transfer.bridge();extension.score()
    for e in ad:atopic.collect(e)
    atopic.score();secondary.main()
    import skin_diagnostics
    skin_diagnostics.extract();skin_diagnostics.report()
 for stage in ('main','redraw','influ'):
    if stage not in stages:continue
    for e in cohorts:
        fits(stage,e,min(workers,5 if e=='193677' else 7),'both' if stage=='main' else 'q')
        compute(e,stage)
    safe_tables(stage)
 if 'mix' in stages:
    fits('mix','306437',workers,'q')
    casemix.extract();casemix.score()
 if 'finite' in stages:finite.fit_more(workers);finite.evaluate()
 if 'swap' in stages:
    import swaps
    swaps.refit(workers)
    if P('results/transfer_summary.csv').exists():swaps.report()
 if 'precise' in stages:
    import precision
    for e in precision.records:precision.refit(e,workers)
 if 'panels' in stages:
    subprocess.run([sys.executable,'scripts/panels.py','run','--workers',str(workers)],check=True)
    subprocess.run([sys.executable,'scripts/panels.py','export'],check=True)
 if 'check' in stages:
    import synthesis,replay,skin_diagnostics,boundary,design_audit
    design_audit.main()
    for key in ('target','main','redraw','influ'):collect.run(key)
    for e in ad:atopic.collect(e)
    skin_diagnostics.extract()
    boundary.raw()
    import pilot_check
    pilot_check.extract()
    synthesis.main()
    replay.check_tables(False)
    subprocess.run(['Rscript','--vanilla','scripts/verify.R'],check=True)
    verify_matrices()
if __name__=='__main__':
 import argparse
 cli=argparse.ArgumentParser()
 cli.add_argument('--input-cache',help='Root holding exact raw/, geo/ and metadata/ files.')
 cli.add_argument('--workers',type=int,default=2)
 cli.add_argument('stages',nargs='*')
 opt=cli.parse_args()
 assert __debug__ and 1<=opt.workers<=7
 stages=opt.stages or ['prepare','source','skin','main','redraw','influ','mix','finite','swap','precise','panels','check']
 assert set(stages)<=set('prepare source skin main redraw influ mix finite swap precise panels check'.split())
 folders()
 if 'prepare' in stages:prepare(opt.input_cache)
 if set(stages)-{'prepare'}:fitall(opt.workers,stages)
 print(stamp(),'Done',stages)
