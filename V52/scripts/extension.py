"""Independent second-stage challenge. Does not replace any primary test."""
from prepare import *
from transfer import old_allocations,cross_risk,fit,score_predictions,persist
from seal import check
from compute import fits
e='306437'
views=dict(M='mixed',P='psoriasis',A='atopic')
def init(public=False):
 if not public:
    assert not P('plan/Extension.sha256').exists() and not list(P('fit').glob('bridge306437*'))
 a=read(e);i=P('metadata/I306437.txt').read_text(encoding='utf8');s=P('metadata/S306437.txt').read_text(encoding='utf8')
 assert len(a)==118 and 'PRJNA1310632' in s
 x=ids(i+s)
 for t in ['SAMN','SRX','GSM']:assert sum(v.startswith(t) for v in x)==len(a)
 assert not any(x&ids(' '.join(P('metadata/'+t+v+'.txt').read_text(encoding='utf8',errors='replace') for t in 'IS')) for v in series)
 if not public:assert not x&set(P('screen/historicalIDs.txt').read_text().split())
 d={z.splitlines()[0]:re.search('Sample_description = Library name: (.*)',z)[1] for z in i.split('^SAMPLE = ')[1:]}
 L=pd.read_csv('raw/GSE306437_raw_counts.csv.gz',index_col=0,keep_default_na=False)
 assert L.index.is_unique and set(d.values())==set(L) and len(d)==len(a)==L.shape[1]
 b=a[a['week 1_(v1)_or_week_12_(v12)']=='V1'].copy()
 b['key']=b.title.str.extract(r'^(\d+)V1(?:L|PL)\d?$')
 b['arm']=b['lesional (ls)_or_nonlesional_(nl)']
 assert b.key.notna().all() and (b.arm.eq('LS')==b.title.str.contains('V1L')).all()
 u=pd.crosstab(b.key,b.arm);assert len(u)==36
 K=sorted(u[(u.LS==1)&(u.NL==1)].index);n=len(K)
 r,t=[b[b.arm==w].set_index('key').loc[K] for w in ['LS','NL']]
 assert n==33 and r.disease.equals(t.disease) and r.batch.equals(t.batch)
 q=L[[d[g] for g in list(r.gsm)+list(t.gsm)]].to_numpy().T
 assert q.dtype.kind in 'iu' and q.min()>=0 and q.max()<2**31 and q.sum(1).min()>0
 C=np.ascontiguousarray(q,dtype='<i4')
 sig={hashlib.sha256(row.tobytes()).hexdigest() for row in C}
 assert len(sig)==2*n and not any(sig&set(P('work/columns'+v+'.txt').read_text().split()) for v in series)
 C.tofile('ext/306437.bin');size=len(L)
 P('ext/306437.cfg').write_text(f'{e} 1 {n} {size} {size} 1\n')
 names=np.array(symbols(L.index.astype(str),'GeneID'),dtype='U')
 _,mask=markerindex(names);np.savetxt('exclude306437.txt',np.array(mask)+1,fmt='%d')
 np.save('work/symbol306437.npy',names)
 f=np.load('source/frozen_predictions.npz')
 ok=pd.Series(names);ok=(~ok.duplicated(keep=False)&ok.ne('')).to_numpy()
 look={g:i for i,g in enumerate(names) if ok[i]}
 si=np.array([j for j,v in enumerate(f['symbol']) if f['unique'][j] and v in look])
 ti=np.array([look[f['symbol'][j]] for j in si])
 assert len(si)==len(set(ti)) and not set(mask)&set(ti) and len(si)>.5*len(f['sg'])
 np.savez('work/map306437.npz',si=si,ti=ti)
 arms=dict(M=np.arange(n),P=np.flatnonzero(r.disease=='Psoriasis'),A=np.flatnonzero(r.disease=='Atopic dermatitis'))
 assert [len(j) for j in arms.values()]==[33,20,13]
 jobs=[];layout={}
 for z,J in arms.items():
    rng=np.random.default_rng([51,int(e),0]);m=len(J)//12
    layout[z]=np.array([rng.permutation(J)[:12*m].reshape(m,12) for _ in range(24)])
    for j,h in enumerate(layout[z]):
        assert len(np.unique(h))==h.size
        jobs.extend([(f'{z}{j}Y{k}',row) for k,row in enumerate(h)])
 assert len(jobs)==96
 write('bridge',e,jobs);np.savez('work/design306437.npz',**layout)
 qc=dict(study=e,rows=size,n=n,cols=2*n,eligiblePsO=len(arms['P']),eligibleAD=len(arms['A']),
         excluded=len(mask),annotated=int((names!='').sum()),min_depth=int(q.sum(1).min()),
         max_depth=int(q.sum(1).max()),bridge=len(jobs),coverage=len(si)/len(f['sg']),mapped=len(si))
 persist(pd.DataFrame([qc]),'mixed_qc');print(qc)
 if not public:
    P('plan/Extension.utc').write_text(stamp())
    seal([P(p) for p in ['plan/Extension.md','plan/Extension.utc','plan/Analysis.sha256','plan/Secondary.sha256','metadata/I306437.txt','metadata/S306437.txt','raw/GSE306437_raw_counts.csv.gz','scripts/extension.py','ext/306437.bin','ext/306437.cfg','ext/bridge306437.txt','exclude306437.txt','work/symbol306437.npy','work/map306437.npz','work/design306437.npz','results/mixed_qc.csv']],'plan/Extension.sha256')
def score():
 f=np.load('source/frozen_predictions.npz');D=np.load('work/design306437.npz')
 j=np.load('work/map306437.npz');si,ti=j['si'],j['ti'];sign=f['sg'][si]
 assert np.array_equal(f['symbol'][si],np.load('work/symbol306437.npy')[ti])
 x=f['p'][:,si];m=f['y'][:,si].mean(1);past=(m.sum()-m)/13
 ab=old_allocations(x.mean(1),m)
 panels=[];primary=[];risk=[]
 for z,name in views.items():
    for j,B in enumerate(D[z]):
        y=[]
        for k in range(len(B)):
            t=fit(e,'bridge',f'{z}{j}Y{k}')
            y.append((t[0,ti]<=.05)&(t[1,ti]*sign>0))
        y=np.asarray(y,float)
        meta=dict(study=e,view=name,draw=j+1,mapped=len(si),total=len(f['symbol']),coverage=len(si)/len(f['symbol']))
        for k,b in enumerate(y):panels.append(dict(panel=k+1,**meta,**score_predictions(x,b[None,:],False,past)))
        primary.append(dict(**meta,**score_predictions(x,y,False,past)))
        if len(y)==2:risk.append(dict(study=e,view=name,draw=j+1,**cross_risk(ab,x.mean(1),y.mean(1))))
 a=pd.DataFrame(primary);persist(a,'mixed_draws');persist(pd.DataFrame(panels),'mixed_panels');persist(pd.DataFrame(risk),'mixed_risk')
 print(a.query('draw==1')[['view','brier','gainBrier','historyBrier','rankLoss','bias']].to_string(index=False))
if __name__=='__main__':
 if sys.argv[1]=='lock':init()
 if sys.argv[1]=='run':
    check('plan/Extension.sha256');check('plan/Analysis.sha256')
    print(stamp(),'separate V52 extension')
    fits('bridge',e,int(sys.argv[2]),'q')
    score();check('plan/Extension.sha256')
