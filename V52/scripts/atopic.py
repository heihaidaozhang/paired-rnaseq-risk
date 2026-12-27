"""Fresh AD study test. Never modifies original or mixed-study results."""
from prepare import *
from seal import check
from transfer import old_allocations,fit,score_predictions,persist
from compute import fits
from secondary import quadratic,bounds,decomp,read as events
from itertools import combinations
ad=['137430','141571','65832']
def path(e):return P('raw')/f'GSE{e}_raw_counts_GRCh38.p13_NCBI.tsv.gz'
def pairing(e):
 a=read(e)
 if e=='65832':
    a['key']=a.title.str.split('_').str[0];a['arm']=a.title.str.split('_').str[1]
    wrong=(a.tissue.eq('lesional skin')!=a.arm.eq('LS'))|(a.source.eq('lesional skin sample')!=a.arm.eq('LS'))
    rejected=set(a.loc[wrong,'key'])
    assert len(rejected)==1 and wrong.sum()==2
    a=a[~a.key.isin(rejected)].copy()
    v=['gender','age']
 else:
    a=a[a.timepoint==('BL' if e=='137430' else 'Baseline')].copy()
    a['key']=a.ptid
    a['arm']=a.tissuetype if e=='137430' else a['tissue disease state'].map({'Les':'LS','Non-Les':'NL'})
    v=['treatment']
    if e=='137430':assert (a.title.str.split('_').str[-1]==a.arm).all()
 assert a.key.notna().all() and a.arm.notna().all() and set(a.arm)=={'LS','NL'}
 u=pd.crosstab(a.key,a.arm);k=sorted(u[(u.LS==1)&(u.NL==1)].index)
 p,n=[a[a.arm==b].set_index('key').loc[k] for b in ['LS','NL']]
 for t in v:assert p[t].equals(n[t])
 with gzip.open(path(e),'rt') as stream:
    h=stream.readline().strip().split('\t');assert h[0]=='GeneID' and len(h)==len(set(h))
 keep=[i for i in k if p.at[i,'gsm'] in h and n.at[i,'gsm'] in h]
 assert len(keep)>=12
 return list(p.loc[keep,'gsm'])+list(n.loc[keep,'gsm']),len(k),len(u)
def init(public=False):
 if not public:
    assert not P('plan/Atopic.sha256').exists()
    assert not any(list(P('fit').glob('bridge'+e+'*')) for e in ad)
 names=[P(t) for t in ['plan/Atopic.md','plan/AtopicQC.md','plan/Atopic.utc','plan/Analysis.sha256','plan/Extension.sha256','plan/CaseMix.sha256','scripts/atopic.py','scripts/secondary.py']]
 if not public:names.extend([P('screen/AD_search.json'),P('screen/AD.jsonl')])
 seen=set() if public else set(P('screen/historicalIDs.txt').read_text().split())
 hashed=set()
 for e in series+['306437']:
    for s in 'IS':seen.update(ids(P('metadata/'+s+e+'.txt').read_text(encoding='utf8',errors='replace')))
    if e=='306437':
        X=np.memmap('ext/306437.bin',dtype='<i4',mode='r',shape=(66,28395))
        hashed.update(hashlib.sha256(v.tobytes()).hexdigest() for v in X)
    else:hashed.update(P(f'work/columns{e}.txt').read_text().split())
 record=[];S=np.load('source/frozen_predictions.npz')
 for e in ad:
    files=[P('metadata/'+s+e+'.txt') for s in 'IS']
    rec=ids(' '.join(f.read_text(encoding='utf8',errors='replace') for f in files));n0=len(read(e))
    assert not rec&seen and not (e in json.loads(P('screen/prior.json').read_text()) if not public else False)
    for prefix in ['GSM','SRX','SAMN']:assert sum(s.startswith(prefix) for s in rec)==n0
    seen.update(rec)
    h,complete,K=pairing(e);n=len(h)//2
    table=pd.read_csv(path(e),sep='\t',index_col=0,keep_default_na=False)
    assert table.index.is_unique and len(set(h))==2*n
    m=table[h].to_numpy().T
    assert m.dtype.kind in 'iu' and m.min()>=0 and m.max()<2**31 and m.sum(1).min()>0
    C=np.ascontiguousarray(m,dtype='<i4')
    seenC={hashlib.sha256(row.tobytes()).hexdigest() for row in C}
    assert len(seenC)==2*n and not seenC&hashed
    hashed|=seenC
    d=len(table);C.tofile(f'ext/{e}.bin');P(f'ext/{e}.cfg').write_text(f'{e} 1 {n} {d} {d} 1\n')
    nm=np.array(symbols(table.index.astype(str),'GeneID'),dtype='U');np.save(f'work/symbol{e}.npy',nm)
    _,mask=markerindex(nm);np.savetxt(f'exclude{e}.txt',np.array(mask)+1,fmt='%d')
    valid=(nm!='')&(~pd.Series(nm).duplicated(keep=False)).to_numpy()
    look={g:i for i,g in enumerate(nm) if valid[i]}
    si=np.array([i for i,g in enumerate(S['symbol']) if S['unique'][i] and g in look]);ti=np.array([look[S['symbol'][i]] for i in si])
    assert len(ti)==len(set(ti)) and not set(ti)&set(mask) and len(si)>=len(S['sg'])/2
    assert len(si)==4504 and np.array_equal(si,np.load('work/map306437.npz')['si'])
    np.savez(f'work/map{e}.npz',si=si,ti=ti)
    rng=np.random.default_rng([51,int(e),0]);pan=n//12
    A=np.array([rng.permutation(n)[:12*pan].reshape(pan,12) for _ in range(24)])
    assert all(len(np.unique(row))==row.size for row in A)
    np.savez(f'work/design{e}.npz',A=A)
    write('bridge',e,[(f'{j}Y{k}',a) for j,z in enumerate(A) for k,a in enumerate(z)])
    r=dict(study=e,project=next(s for s in rec if s.startswith('PRJNA')),total=n0,codes=K+int(e=='65832'),labelConflicts=int(e=='65832'),complete=complete,eligible=n,rows=d,annotated=int((nm!='').sum()),excluded=len(mask),mapped=len(si),coverage=len(si)/len(S['sg']),panels=pan,bridge=24*pan,distinct=int(len(np.unique(A))),depthMin=int(m.sum(1).min()),depthMax=int(m.sum(1).max()))
    print('QC',r);record.append(r)
    names.extend(files+[path(e)]+[P(t) for t in [f'ext/{e}.bin',f'ext/{e}.cfg',f'ext/bridge{e}.txt',f'exclude{e}.txt',f'work/map{e}.npz',f'work/design{e}.npz',f'work/symbol{e}.npy']])
 assert len(hashed)==2354+2*sum(t['eligible'] for t in record)
 persist(pd.DataFrame(record),'ad_qc')
 if not public:
    P('plan/Atopic.utc').write_text(stamp())
    seal(names+[P('results/ad_qc.csv')],'plan/Atopic.sha256')
def collect(e):
 F=np.load('source/frozen_predictions.npz');M=np.load(f'work/map{e}.npz')
 si,ti=M['si'],M['ti'];sg=F['sg'][si]
 assert np.array_equal(F['symbol'][si],np.load(f'work/symbol{e}.npy')[ti])
 D=np.load(f'work/design{e}.npz')['A']
 t={'row':si+1}
 for j,b in enumerate(D):
    for k in range(len(b)):
        x=fit(e,'bridge',f'{j}Y{k}')
        t[f'y{j+1}_{k+1}']=((x[0,ti]<=.05)&(sg*x[1,ti]>0)).astype('uint8')
 pd.DataFrame(t).to_csv(f'replay/target{e}.tsv.gz',sep='\t',index=False,lineterminator='\n',compression={'method':'gzip','mtime':0})
def score():
 main=[];panels=[];curves=[];risks=[];effects=[];stability=[];ranges=[]
 for e in ad:
    f,s,ix,Y=events(e);x=f[:,ix];q=x.mean(1);m=s[:,ix].mean(1);past=(m.sum()-m)/13
    meta=dict(study=e,mapped=len(ix),total=f.shape[1],coverage=len(ix)/f.shape[1])
    a=old_allocations(q,m);v=q[a['hold']]
    poly=list(quadratic(q,m));curves.extend([dict(study=e,**p) for p in poly])
    rows=[]
    for j,y in enumerate(Y):
        g=dict(**meta,draw=j+1,**score_predictions(x,y,False,past))
        main.append(g);rows.append(g);effects.append(dict(study=e,draw=j+1,**decomp(x,y)))
        for k,u in enumerate(y):panels.append(dict(**meta,draw=j+1,panel=k+1,**score_predictions(x,u[None,:],False,past)))
        if len(y)>1:
            rates=y.mean(1);pairs=list(combinations(rates,2))
            h=np.mean([(v-u)*(v-w) for u,w in pairs],axis=(0,2))
            vals=dict(positive=np.mean((a['positive']-h)**2),split=np.mean((a['split']-h[:,None])**2),averaged=np.mean((a['split'].mean(1)-h)**2),raw=np.mean((a['raw']-h)**2))
            gaps={z+'Gap':u-vals['positive'] for z,u in vals.items() if z!='positive'}
            for p in poly:
                assert abs(gaps[p['method']+'Gap']-p['a']-p['b']*rates.mean()-p['c']*np.mean([u*w for u,w in pairs]))<1e-13
            risks.append(dict(study=e,draw=j+1,panels=len(y),internal=a['H0'].mean(),external=h.mean(),**vals,**gaps))
    z=pd.DataFrame(rows);b=z.bias
    stability.append(dict(**meta,overFirst=b.iloc[0]>1e-14,first=b.iloc[0],above=int((b>1e-14).sum()),median=b.median(),minimum=b.min(),maximum=b.max(),wins=(z.gainBrier>1e-14).sum(),winsHist=(z.historyBrier-z.brier>1e-14).sum(),historyRate=m.mean()))
    ranges.append(dict(study=e,**bounds(f,s,ix,Y[0])))
 for t,v in [('draws',main),('panels',panels),('curves',curves),('risk',risks),('decomp',effects),('stability',stability),('bounds',ranges)]:
    persist(pd.DataFrame(v),'ad_'+t)
 print(pd.DataFrame(stability).to_string(index=False))
if __name__=='__main__':
 if sys.argv[1]=='lock':init()
 if sys.argv[1]=='run':
    for key in ['Analysis','Extension','CaseMix','Atopic']:check('plan/'+key+'.sha256')
    print(stamp(),'AD challenge starts')
    for e in ad:fits('bridge',e,int(sys.argv[2]),'q');collect(e)
    score();check('plan/Atopic.sha256')
