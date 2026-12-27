"""Optional portability audit. Use a fresh extraction after raw52.py prepare.
No changes to frozen rules. No outcome in the target runs is used to train a predictor.
This audit is not a new statistical test. See plan/Portability.md.
"""
from pathlib import Path as P
import argparse, csv, gzip, hashlib, sys
import numpy as np
import pandas as pd
from raw52 import verify_matrices, fits, skin, cohorts, ad, collect, atopic, transfer
from score import logistic, get_list, compute, TOL
from seal import stamp

def historical(workers):
    fits('hist','154200',workers,'both')
    def tab(k):
        f=P('fit/hist154200_'+k+'_both.bin')
        assert f.with_suffix('.ok').is_file(), f
        return np.fromfile(f,dtype='<f8').reshape(6,-1)
    ref=np.loadtxt('payload/source_list.tsv',skiprows=1,dtype=int)
    ii,sg=get_list('154200',tab('D'),.05)
    print('source rows',len(ii),'expected',len(ref),'sign and list equality',
          np.array_equal(ref,np.c_[ii+1,sg]),flush=True)
    if not np.array_equal(ref,np.c_[ii+1,sg]):
        raise ValueError('Source rerun selected different features. Inspect before transfer.')
    old=pd.read_csv('replay/origin.tsv.gz',sep='\t',float_precision='round_trip').to_numpy().T
    p=logistic(np.array([tab('P'+str(k))[2,ii]*sg for k in range(14)]))
    z=np.stack([tab('Y'+str(k))[:2,ii] for k in range(14)])
    y=((z[:,0,:]<=.05)&(z[:,1,:]*sg>0)).astype('uint8')
    names=np.load('payload/labels.npz')['154200']
    unique=pd.Series(names)
    v=(~unique.duplicated(keep=False)&unique.ne('')).iloc[ii].to_numpy()
    np.savez_compressed('source/frozen_predictions.npz',p=old[:14],sg=sg.astype('int8'),y=old[14:].astype('uint8'),
                        unique=v,ix=ii,symbol=names[ii])
    return dict(stage='hist',study=154200,view='source',features=len(ii),eventCalls=y.size,
                eventDiscrepancies=int(np.sum(y!=old[14:])),maxForecastError=np.max(abs(old[:14]-p)),
                aboveSourceTolerance=bool(np.max(abs(old[:14]-p))>=5e-11))

def record(stage,study,view,rows,y1,y2,old,new,extra=None):
    assert y1.shape==y2.shape
    def sign(x):return int(x>TOL)-int(x< -TOL) if np.isfinite(x) else 0
    assert np.isfinite(old)==np.isfinite(new)
    r=dict(stage=stage,study=study,view=view,features=rows,eventCalls=y1.size,
           eventDiscrepancies=int((y1!=y2).sum()),gapOriginal=old,gapRerun=new,
           gapDifference=abs(new-old),directionMismatch=sign(new)!=sign(old),
           aboveScoreTolerance=abs(new-old)>5e-12)
    if extra:r.update(extra)
    return r

def compare_count_runs(w):
    verify_matrices()
    assert P('prefit/.ready').is_file()
    a=[historical(w)]
    print(stamp(),'Historical check',a[0],flush=True)
    for e in skin:
        fits('bridge',e,w,'q')
    collect.targets2()
    for e in ad:atopic.collect(e)
    transfer.bridge()
    orig=pd.read_csv('expected/transfer_summary.csv',float_precision='round_trip')
    for r in orig.itertuples():
        key=str(r.study)+dict(mixed='M',psoriasis='P',atopic='A').get(r.view,'')
        file='target'+key+'.tsv.gz'
        df=[pd.read_csv(P(d)/file,sep='\t') for d in ('prefit','replay')]
        assert list(df[0])==list(df[1]) and np.array_equal(df[0].row,df[1].row)
        y1,y2=[t.to_numpy()[:,1:] for t in df]
        p=np.load('source/frozen_predictions.npz')['p'][:,df[0].row.to_numpy()-1]
        c=p.mean(1,keepdims=True)
        gain=np.mean([np.mean((c-u)**2-(p-u)**2) for u in y2[:,:r.panels].T])
        a.append(record('bridge',r.study,r.view,r.mapped,y1,y2,r.gainBrier,gain))
    for e in cohorts:
        fits('main',e,w,'both')
        compute(e,'main')
        collect.forecasts(e)
        old,new=[np.load(P(k)/('forecasts'+e+'.npz')) for k in ('prefit','replay')]
        df=[pd.read_csv(P(d)/('main'+e+'.csv'),float_precision='round_trip').query('alpha==0.05 and beta==0.05')
            for d in ('expected','results')]
        assert all(len(t)==8 for t in df) and np.array_equal(df[0].rows,df[1].rows)
        n=int(df[0].iloc[0].rows)
        fields={}
        for k,name in enumerate(['maxForecastError','maxVoomError']):
            dev=abs(old['p'][:,k]-new['p'][:,k])
            fields[name]=np.max(dev) if dev.size else np.nan
        # One empty study omits the entire score column. Empty means undefined, never zero.
        gaps=[]
        for t in df:
            assert (t.rows==n).all()
            if n==0:
                assert 'delta' not in t or t['delta'].isna().all()
                gaps.append(np.nan)
            else:
                assert 'delta' in t and np.isfinite(t['delta']).all()
                gaps.append(float(t['delta'].mean()))
        a.append(record('main',int(e),'procedure',n,old['y'],new['y'],gaps[0],gaps[1],fields))
    t=pd.DataFrame(a)
    assert len(t)==14
    t.to_csv('checks/platform_scores.csv',index=False,lineterminator='\n',float_format='%.17g')
    print(t[['stage','study','view','eventDiscrepancies','gapDifference','maxForecastError']].to_string(index=False))
    print('Maximum probability discrepancy',t.maxForecastError.max(),'maximum gap discrepancy',t.gapDifference.max())
    print('Outcome discrepancies',t.eventDiscrepancies.sum(),'direction mismatches',(t.directionMismatch==True).sum())
    return t

def digest_check():
    path=P('payload/fit_checksums.tsv.gz')
    hashes={}
    if path.exists():
        with gzip.open(path,'rt',encoding='ascii') as f:
            for r in csv.DictReader(f,delimiter='\t'):
                if r['stage'] in ('hist','main','bridge'):
                    hashes[r['stage'],r['study'],r['job']]=r['fitSHA256']
    counts=[]
    for stage,group in [('hist',['154200']),('main',cohorts),('bridge',skin)]:
        for e in group:
            tags=[x.split()[0] for x in P(f'ext/{stage}{e}.txt').read_text().splitlines()]
            mode='q' if stage=='bridge' else 'both'
            diff=0
            for tag in tags:
                p=P('fit')/f'{stage}{e}_{tag}_{mode}.bin'
                assert p.is_file() and p.with_suffix('.ok').is_file()
                if hashes:diff+=hashlib.sha256(p.read_bytes()).hexdigest()!=hashes[stage,e,tag]
            counts.append(dict(stage=stage,study=e,assays=len(tags),differentBytes=diff if hashes else None))
    z=pd.DataFrame(counts)
    assert z.assays.sum()==986 and (not hashes or len(hashes)==986)
    z.to_csv('checks/platform_fits.csv',index=False,lineterminator='\n')
    print('Assays',len(hashes) or z.assays.sum(),'different binary hashes',
          int(z.differentBytes.sum()) if hashes else 'reference digest file not supplied')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--workers',type=int,default=1,choices=range(1,8))
    p.add_argument('--digests-only',action='store_true')
    args=p.parse_args()
    if not __debug__:raise SystemExit('Enable Python assertions.')
    if not args.digests_only:scores=compare_count_runs(args.workers)
    digest_check()
    if not args.digests_only:
        if scores.eventDiscrepancies.sum() or (scores.directionMismatch==True).any():
            raise SystemExit('Substantive discrepancies found. Review before interpreting.')
        if (scores.aboveSourceTolerance==True).any() or (scores.aboveScoreTolerance==True).any():
            print('Review numerical differences exceeding the reference tolerances.')
