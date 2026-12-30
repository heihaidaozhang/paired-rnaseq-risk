"""Independent audit of score comparisons from deposited-pair inputs and saved tests.
Read aggregate tables from a completed run. No production prediction/scoring imports.
"""
from pathlib import Path
from collections import Counter
import os, csv, hashlib, json, argparse
import numpy as np
import pandas as pd
from scipy.special import expit, logit
from scipy.stats import false_discovery_control

HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
def version(key,folder):
    staged=ROOT/'upstream'/key
    default=staged if staged.exists() else ROOT.parent/folder
    return Path(os.environ.get(key,str(default))).resolve()
V54=version("V54","Panel信息成本V54")
V55=version("V55","Panel冻结验证V55")
V56=version("V56","Panel冻结验证V56")
PREV=['197056','268958','157194','330551','193309','151243','155176','311770']
MARKERS='IL17A IL17F IL19 IL36G DEFB4A CXCL1 CXCL2 CXCL8 CCL20 LCN2 PI3 S100A7 S100A8 S100A9'.split()
RESERVED=set(('RPLP0 RPL13A RPS18 PPIA TBP HPRT1 GUSB YWHAZ PTPRC CD3D CD3E CD79A LST1 TYROBP '
              'PECAM1 VWF EMCN KDR RAMP2 CDH5 COL1A1 COL1A2 COL3A1 DCN LUM FAP EPCAM KRT8 KRT18 KRT19 KRT7 MUC1 '
              'MKI67 TOP2A BIRC5 UBE2C CDC20 CCNB1 CA9 SLC2A1 LDHA VEGFA BNIP3 PDK1 HBA1 HBA2 HBB ALAS2 GYPA AHSP '
              'ISG15 IFIT1 IFIT3 MX1 OAS1 STAT1').split())
EPS=1e-10
def rows(file):
    with Path(file).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def digest(x):return hashlib.sha256(x).hexdigest()
def matrix(e,source,inputs):
    n0,p0=map(int,(inputs/(e+'.cfg')).read_text().split()[2:4])
    names=np.load(inputs/(e+'.npy')).tolist()
    counts=np.fromfile(inputs/(e+'.bin'),dtype='<i4').reshape(2,n0,p0)
    assert min(len(names),p0)==max(len(names),p0) and counts.min()>=0 and n0>=18
    freq=Counter(names)
    lookup={n:j for j,n in enumerate(names) if n and freq[n]==1}
    mask=[i for i,n in enumerate(names) if n in RESERVED]
    assert [i+1 for i in mask]==[int(x) for x in (source/f'exclude{e}.txt').read_text().split()]
    indices=np.array([j for j,g in enumerate(F['symbol']) if g in lookup and F['unique'][j]])
    assert len(indices)>=2571
    loc=np.array([lookup[g] for g in F['symbol'][indices]])
    markers=[lookup[g] for g in MARKERS if g in lookup]
    assert markers
    random=np.random.default_rng(int(e)+570000)
    first=random.permutation(n0)
    plan=[first[:18]]+[random.permutation(n0)[:18] for _ in range(11)]
    plan.extend(first[18:18*(min(3,n0//18))].reshape(-1,18))
    assert len(set(np.hstack([plan[0],*plan[12:]])))==18*(len(plan)-11)
    return counts,indices,loc,markers,mask,plan
def clip_project(x,total):
    if total==x.sum():return x.copy()
    y=x if x.sum()<total else 1-x
    t=total if x.sum()<total else len(x)-total
    # Increasing shift saturates the largest components. Remove them in order.
    s=np.sort(y)
    free=np.arange(1,len(x)+1)
    shifts=(t-(len(x)-free)-np.cumsum(s))/free
    i=np.where(s+shifts<=1+2.e-14)[0]
    if not len(i):z=np.ones_like(s)
    else:
        l=i[-1];h=s[l]
        mask=y<=h
        move=(t-np.sum(~mask)-y[mask].sum())/mask.sum()
        z=np.minimum(1.,y+move)
    out=z if x.sum()<total else 1-z
    assert abs(out.sum()-total)<2.e-8
    return out
def lock_projection(p,target,steps):
    # Recreate the numerical stopping convention for the archived digest only.
    l=-np.ones(len(p))
    h=np.ones(len(p))
    for _ in range(steps):
        mid=.5*(l+h)
        candidate=np.clip(mid.reshape(-1,1)+p,0.,1.)
        low=candidate.mean(1)<target
        l[low]=mid[low]
        h[~low]=mid[~low]
    return candidate

def forecasts(C,ids,idx,loc,markers,ps):
    paired=C[:,ids,:].astype(float)
    log=np.log2((paired*1.e6)/paired.sum(2,keepdims=True)+.5)
    differences=log[0]-log[1]
    signed=differences[:,loc]*F['sg'][idx]
    means=signed.sum(0)/6
    ss=((signed-means)**2).sum(0)
    z=means/np.sqrt((ss/5+.25)/6)
    indicator=int(ps)*2-1
    m=differences[:,markers].mean()/3
    frac=(z>1).mean()
    b=sum(frac>=v for v in B['breaks2'])
    coh=4*(frac-.5)
    frozen=F['p'][:,idx]
    old=F['y'][:,idx].astype(float)
    history=(.5+old.sum(0)-old)/14
    f=logit(frozen).clip(-6,6)*.5
    g=logit(history)*.5
    gene=z.clip(-6,6)*.5
    allmodels={'Frozen':frozen,'History':history}
    for name,features in [('Source',[]),('Marker',[m]),('Gene',[gene]),('Diagnosis',[indicator]),
                          ('Coherence',[coh]),('Main',[indicator,m,gene,coh]),
                          ('Bit2',[int(b==j) for j in [1,2,3]])]:
        a=B[name]
        assert len(a)==3+len(features)
        x=a[0]+a[1]*f+a[2]*g
        for mult,v in zip(a[3:],features):x=x+mult*v
        allmodels[name]=expit(x) if name=='Source' else np.ascontiguousarray(expit(x))
    allmodels['Stack']=sum(weight*allmodels[k] for k,weight in W.items())
    allmodels['Ensemble']=sum(allmodels[k] for k in ['Marker','Diagnosis','Gene','Coherence'])/4
    totals=np.sort([allmodels[k].sum(1) for k in ['Source','Marker','Gene','Coherence','Bit2']],axis=0)[2]
    allmodels['Projected']=np.array([clip_project(x,t) for x,t in zip(allmodels['Main'],totals)])
    c=allmodels['Coherence'].mean()
    lo=max(0,int(np.floor((c-.209)*len(loc))))
    hi=min(len(loc),int(np.ceil((c+.209)*len(loc))))
    allmodels['SafeGene']=np.array([clip_project(x,min(max(x.sum(),lo),hi)) for x in allmodels['Gene']])
    common=np.median([allmodels[k].mean(1) for k in ['Gene','Marker','Source','Bit2','Coherence']],axis=0)
    pin={'Projected':lock_projection(allmodels['Main'],common,42)}
    pin['Stack']=sum(weight*allmodels[k] for k,weight in W_HASH.items())
    pg=allmodels['Gene']
    target=pg.mean(1).clip(lo/len(loc),hi/len(loc))
    pin['SafeGene']=pg.copy()
    moved=target!=pg.mean(1)
    if moved.any():pin['SafeGene'][moved]=lock_projection(pg[moved],target[moved],49)
    for name,v in pin.items():assert np.max(abs(v-allmodels[name]))<1e-12
    return {k:allmodels[k] for k in ['Gene','Main','Stack','Projected','Ensemble','SafeGene']},lo,hi,pin
def fitted(C,outcomes,mask,path):
    z=np.fromfile(path,dtype='<f8').reshape(3,8,C.shape[-1])
    assert np.isfinite(z).all()
    common=np.all(z[:,0]==1,axis=0)
    mx=0.
    for model,ids in zip(z,[outcomes[:6],outcomes[6:],outcomes]):
        x=C[:,ids,:].astype(float)
        x[:,:,mask]=0.
        # Integer threshold for cpm >=1. Avoid rounded division.
        keep=np.sum((x*1.e6)>=x.sum(2,keepdims=True),axis=(0,1))>=len(ids)
        assert np.array_equal(keep,model[0].astype(bool))
        for incl,raw,adj in [(keep,1,3),(keep,4,6),(common,1,7)]:
            pv=np.ones(len(keep))
            if incl.any():pv[incl]=false_discovery_control(model[raw,incl],method='bh')
            mx=max(mx,float(np.max(abs(pv-model[adj]))))
            assert np.array_equal(pv<=.05,model[adj]<=.05)
            model[adj]=pv
    assert mx<1e-10
    return z,mx
def rank(q,y):
    """Use numbers of tied and lower-scoring positives/negatives."""
    yy=y==1
    k=int(yy.sum())
    n=y.size
    if not k:return np.nan,0.,0.,np.nan
    total=[]
    for row in q:
        pos=np.sort(row[yy])
        neg=np.sort(row[~yy])
        l=neg.searchsorted(pos,'left');r=neg.searchsorted(pos,'right')
        true=k-pos.searchsorted(pos,'left')
        ap=(true/(true+len(neg)-l)).mean()
        auc=(l+r).mean()/(2*len(neg)) if k!=n else np.nan
        z=np.partition(row,-100)[-100]
        s=100-np.count_nonzero(row>z)
        top=(np.count_nonzero(pos>z)+s*np.count_nonzero(pos==z)/np.count_nonzero(row==z))/100
        total.append([auc,ap,top,top*n/k])
    return np.mean(total,axis=0)
def events(z,loc,idx):
    q=z[:,:,loc]
    for name,bh,fc,alpha,cut in [('QL',3,2,.05,0.),('voom',6,5,.05,0.),('common',7,2,.05,0.),
                                 ('strict',3,2,.01,0.),('relaxed',3,2,.1,0.),('effect',3,2,.05,1.)]:
        active=(q[:,bh]<=alpha)&(np.sign(q[:,fc])==F['sg'][idx])&(np.abs(q[:,fc])>=cut)
        yield name,active.astype(np.int64)
def loss(p,y):
    return np.array([[(abs((p-u).mean(1))).mean(),np.square(p-u).mean()] for u in y])
def equivalent(name,key,row,truth,errors):
    if truth is None:return
    assert row.keys()==truth.keys(),(name,key,set(row)^set(truth))
    for field,value in row.items():
        original=truth[field]
        if isinstance(value,str):
            assert original==value,(key,value,original)
            continue
        if original in ['','nan','NA']:
            assert np.isnan(value),(key,value,original)
            continue
        err=abs(float(original)-value)
        assert err<1e-9,(name,key,field,original,value)
        errors[field]=max(errors[field],float(err))
def alternatives(method,v,reference,p,ref,y):
    (a,h),(b,g),(c,j)=v-reference
    small_a=(a+b)/2
    small_b=(g+h)/2
    d=p.mean(0)-ref.mean(0)
    z=y[2]-.5*(y[0]+y[1])
    term=-2*(np.mean(p)-np.mean(ref))*z.mean()
    align=-2*np.cov(d,z,bias=True)[0,1]
    assert abs(j-small_b-term-align)<1e-11
    return dict(method=method,db6=small_b,da6=small_a,db12=j,da12=c,
                dbA=h,dbB=g,daA=a,daB=b,reverse=int(small_a>EPS and small_b>EPS and j<-EPS and c<-EPS),
                strict=int(min(a,b,h,g)>EPS and max(c,j)<-EPS),
                opposite=int(max(small_b,small_a)<-EPS and min(j,c)>EPS),
                flipB=int(flip(small_b,j)),flipA=int(flip(small_a,c)),gap=d.mean(),
                yield6=y[:2].mean(),yield12=y[2].mean(),rate_term=term,alignment=align,
                change=j-small_b,predicted_gain=int((j-small_b)*d.mean() < -EPS))
def flip(a,b):
    return a>EPS and b<-EPS or b>EPS and a<-EPS

def swaps(d,y,groups,b):
    if b>=-EPS:return 0
    # Signed cumulative attainable gains in units of Brier.
    changes=[]
    for g in np.unique(groups):
        pos=np.sort(d[(groups==g)&(y==1)])
        neg=np.sort(d[(groups==g)&(y==0)])
        for x,z in zip(pos[::-1],neg):
            if x<=z:break
            changes.append(x-z)
    z=np.cumsum(sorted(changes,reverse=True))*2/len(d)+b
    idx=z.searchsorted(-EPS)
    return int(idx)+1 if idx<len(z) else -1

def extremes(q,p,Y,r):
    x1,x2,y=Y
    n=len(y);k=int(y.sum());r1=int(x1@y);r2=int(x2@y)
    # Score cost of assigning a one instead of zero, computed from residuals.
    base=np.mean(q*q)-np.mean(p*p)
    inc=(((q-1)**2-q**2)-((p-1)**2-p**2)).mean(0)/n
    code=x1*2+x2
    cells=[np.where(code==g)[0] for g in range(4)]
    def possible(s):
        order=np.sort(s)
        return np.r_[0,np.cumsum(order)],np.r_[0,np.cumsum(order[::-1])]
    lb,ub=possible(inc)
    low0,hi0=base+lb[k],base+ub[k]
    # Enumerate full calls in the 00 stratum rather than 11.
    u=np.arange(len(cells[0])+1)
    demands=np.array([u,k-r1-u,k-r2-u,r1+r2+u-k])
    valid=np.all((demands>=0)&(demands<=np.array([len(g) for g in cells])[:,None]),axis=0)
    quotas=demands[:,valid]
    aa=np.full(quotas.shape[1],base);cc=aa.copy()
    for cell,z in zip(cells,quotas):
        l,h=possible(inc[cell])
        aa+=l[z];cc+=h[z]
    low,hi=aa.min(),cc.max()
    b=r['db12'];af=r['da12']
    sat=af<-EPS and min(r['db6'],r['da6'])>EPS
    d=q.mean(0)-p.mean(0)
    return dict(n_genes=n,k=k,r1=r1,r2=r2,b_count_min=low0,b_count_max=hi0,b_overlap_min=low,
                b_overlap_max=hi,t_min=quotas[3].min(),t_max=quotas[3].max(),b_half=r['db6'],a_half=r['da6'],
                a_full=af,b_full=b,swaps_fixed_cells=swaps(d,y,code,b),swaps_count_only=swaps(d,y,code*0,b),
                count_possible=int(sat and low0<-EPS),count_forced=int(sat and hi0<-EPS),
                overlap_possible=int(sat and low<-EPS),overlap_forced=int(sat and hi<-EPS),
                reversed=r['reverse'],b_count_width=hi0-low0,b_overlap_width=hi-low)
def group_summary(part,scope):
    s={'N':len(part)}
    for f in ['db6','da6','db12','da12','yield6','yield12','gap','rate_term','alignment','change']:
        s[f]=np.mean([v[f] for v in part])
    for f in ['reverse','strict','opposite','flipB','flipA','predicted_gain']:
        s[f]=sum(v[f] for v in part)
    i,j,a,b=(s[k] for k in ['db6','db12','da6','da12'])
    s.update(scope=scope,flippedB=int(flip(i,j)),flippedA=int(flip(a,b)),
             mean_dual=int(i>EPS and a>EPS and j<-EPS and b<-EPS),
             mean_opposite=int(i<-EPS and a<-EPS and j>EPS and b>EPS))
    return s
def init():
    global F,B,W,W_HASH
    F=dict(np.load(V55/'base52/payload/frozen_source.npz'))
    B={r['term']:[float(t) for k,t in r.items() if k.startswith('b') and t]
       for r in rows(V55/'results/parameters.csv') if r['omitted']=='All'}
    W={r['method']:float(r['weight']) for r in rows(V55/'plan/weights.csv') if float(r['weight'])}
    W_HASH={k:v for k,v in pd.read_csv(V55/'plan/weights.csv').itertuples(index=False,name=None) if v}
    RESERVED.update((V55/'base52/random43.txt').read_text().split())
def index_tables(paths):
    packed={}
    for name,keys in paths.items():
        values=rows(name)
        data={tuple(v[k] for k in keys.split()):v for v in values}
        assert len(data)==len(values)
        packed[name.stem]=data
    return packed
def execute(tag,folder,plan,base,studies,make_case,preflight=False):
    init()
    rec=index_tables({plan/'assignments.csv':'study assignment',plan/'predictions.csv':'study assignment method'})
    tables={'scores':'study assignment method role','contrasts':'study assignment method endpoint',
            'bounds':'study assignment endpoint','summary':'study method endpoint scope'}
    if not preflight:rec.update(index_tables({folder/(k+'.csv'):v for k,v in tables.items()}))
    errors=Counter()
    summary=Counter()
    groups={}
    count={}
    def test(name,row,keys):
        ky=tuple(str(row[k]) for k in keys.split())
        equivalent(name,ky,row,rec[name].pop(ky),errors)
        summary[name]+=1
    for e in studies:
        C,idx,loc,mask,seq,feature_function,verify_role=make_case(e)
        n=len(loc)
        jobs=np.asarray(seq) if preflight and not (base/(e+'.txt')).exists() else np.loadtxt(base/(e+'.txt'),dtype=int,ndmin=2)-1
        assert jobs.shape==(len(seq),len(seq[0])) and np.array_equal(np.asarray(seq),jobs)
        count[e]=len(seq)
        for j,u in enumerate(seq,1):
            coeff,lo,hi,pin=feature_function(u)
            shared=dict(study=e,assignment=j,disjoint=int(j==1 or j>=13))
            row=dict(**shared,cohort=C.shape[1],genes=n,lo=lo,hi=hi,roles=digest(np.array(u,dtype='<i4').tobytes()))
            if verify_role:row=verify_role(row,u)
            test('assignments',row,'study assignment')
            for name,v in coeff.items():
                target=rec['predictions'].pop((e,str(j),name))
                # A bisection and an active-set solve can round individual scores
                # differently when the exact value falls on a 10-decimal boundary.
                exact=digest(np.ascontiguousarray(v.round(10),dtype='<f8').tobytes())==target['digest']
                if exact:summary['solver_hash_agreements']+=1
                elif name not in pin:summary['unexpected_'+name]+=1
                if digest(np.ascontiguousarray(pin.get(name,v).round(10),dtype='<f8').tobytes())==target['digest']:
                    summary['stopping_convention_hash_agreements']+=1
                else:summary['stopping_disagreements_'+name]+=1
                if name in pin:errors['solver_or_parser_difference']=max(errors['solver_or_parser_difference'],float(np.max(abs(pin[name]-v))))
                summary['forecast_matrices']+=1
            path=base/f'{e}_{j}.bin'
            if preflight and not path.exists():continue
            z,err=fitted(C,u[-12:],mask,path)
            errors['BH_reconstruction']=max(errors['BH_reconstruction'],err)
            summary['edgeR_and_voom_fit_pairs']+=3
            if preflight:continue
            for typ,y in events(z,loc,idx):
                ref=coeff['Gene'];loss0=loss(ref,y)
                moved=int(np.max(abs(coeff['SafeGene']-ref))>EPS)
                for name,v in coeff.items():
                    if typ!='QL' and name!='Main':continue
                    costs=loss(v,y)
                    if typ=='QL':
                        for role,h,(rate,bri) in zip(['A','B','full'],y,costs):
                            auc,ap,p100,lift=rank(v,h)
                            row=dict(**shared,method=name,role=role,n=n,count=h.sum(),observed=h.mean(),
                                     forecast=v.mean(),brier=bri,mae=rate,bias=v.mean()-h.mean(),auc=auc,
                                     ap=ap,p100=p100,lift=lift,covered=int(lo<=h.sum()<=hi),moved=moved)
                            test('scores',row,tables['scores'])
                    if name=='Gene':continue
                    contrast=alternatives(name,costs,loss0,v,ref,y)
                    row=dict(**shared,endpoint=typ,**contrast)
                    test('contrasts',row,tables['contrasts'])
                    groups.setdefault((e,name,typ),[]).append(row)
                    if name=='Main':
                        z0=extremes(v,ref,y,contrast)
                        test('bounds',dict(**shared,endpoint=typ,**z0),tables['bounds'])
        print('PASS',tag,e,flush=True)
    for (e,k,typ),data in groups.items():
        for span,part in [('first',data[:1]),('repeat',data[:12]),('separate',[v for v in data if v['disjoint']])]:
            row=dict(study=e,method=k,endpoint=typ,**group_summary(part,span))
            test('summary',row,tables['summary'])
    assert all(len(table)==0 for table in rec.values()),[(k,len(table)) for k,table in rec.items()]
    assert summary['stopping_convention_hash_agreements']==summary['forecast_matrices'],summary
    report=dict(studies=count,checked=summary,max_errors=errors)
    print(json.dumps(summary,sort_keys=True))
    if not preflight:(HERE/(tag+'.json')).write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
    return report

def history(e):
    source=V54 if e in PREV[:3] else V55
    C,idx,loc,markers,mask,seq=matrix(e,source,source/'geo54/inputs')
    def pred(u):
        assert len(set(u))==18
        return forecasts(C,u[:6],idx,loc,markers,e in ('197056','268958'))
    return C,idx,loc,mask,seq,pred,None
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    ap=argparse.ArgumentParser()
    ap.add_argument('--preflight',action='store_true')
    args=ap.parse_args()
    execute('historic',ROOT/'results',ROOT/'plan',ROOT/'private',PREV,history,args.preflight)
