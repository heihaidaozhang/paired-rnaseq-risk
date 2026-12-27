from analysis import *
import re,collections,urllib.request,sys
def fetch():
    P('inputs').mkdir(exist_ok=True)
    for r in pd.read_csv('code/sources.csv').itertuples():
        f=P('inputs')/r.file
        if not f.exists():
            a=urllib.request.urlopen(r.url,timeout=180).read()
            assert hashlib.sha256(a).hexdigest()==r.sha256,'Check GEO release '+r.file
            f.write_bytes(a)
        assert hashlib.sha256(f.read_bytes()).hexdigest()==r.sha256,f
def sample(e):
    new=e=='306437'
    counts=pd.read_csv('inputs/GSE306437_raw_counts.csv.gz' if new else 'inputs/C121212.gz',sep=',' if new else '\t',index_col=0,keep_default_na=False)
    if not new:
        assert hashlib.sha256(np.asarray(counts.index,dtype='<i8').tobytes()).hexdigest()=='5cce12485cbd8ecbf237b1138a514bdafc62b8c70ff583e2072f58eb395d62ce'
    by=collections.defaultdict(list)
    for row in P('inputs/I'+e+'.txt').read_text(encoding='utf8').split('^SAMPLE = ')[1:]:
        title=re.search('!Sample_title = (.*)',row)[1].strip()
        if new:
            x=dict(re.findall(r'!Sample_characteristics_ch1 = ([^:\n]+): ([^\n]*)',row))
            if x['week 1_(v1)_or_week_12_(v12)']!='V1':continue
            k=re.fullmatch(r'(\d+)V1(?:L|PL)\d?',title)[1]
            ls=x['lesional (ls)_or_nonlesional_(nl)']=='LS'
            p=x['disease']=='Psoriasis'; b=x['batch']
            col=re.search('!Sample_description = Library name: (.*)',row)[1].strip()
        else:
            m=re.fullmatch(r'(AD|PSO)_(\d+)_(lesional|non-lesional)',title)
            if not m:continue
            g,num,arm=m.groups();k=g+num;p=g=='PSO';b='all';ls=arm=='lesional'
            assert 'skin type: '+arm+'\n' in row
            col=row.splitlines()[0]
        if col in counts.columns:by[k].append((ls,col,p,b))
    pairs=[sorted(v,reverse=True) for k,v in sorted(by.items()) if sorted(t[0] for t in v)==[False,True]]
    assert all(r[2:]==t[2:] for r,t in pairs)
    ps=np.array([r[2] for r,t in pairs]);batch=np.array([r[3] for r,t in pairs])
    assert (len(ps),sum(ps))==((33,20) if new else (46,26)),(e,len(ps),sum(ps))
    cols=[v[j][1] for j in [0,1] for v in pairs]
    assert len(cols)==len(set(cols))
    z=counts[cols].to_numpy().T
    assert (z>=0).all() and np.array_equal(z,z.astype('<i4'))
    if new:assert hashlib.sha256(np.ascontiguousarray(z,dtype='<i4').tobytes()).hexdigest()=='92391373dbaf28674ab4bf64f124a2d31291233d9dbedc4376c4106601701bab'
    label=np.load(B/'payload/labels.npz')[e if new else '137430']
    assert len(label)==z.shape[1]
    freq=collections.Counter(label)
    return ps,batch,z*1.e6/z.sum(1,keepdims=True),{g:j for j,g in enumerate(label) if g and freq[g]==1}
def contrast(ps,b):
    rng=np.random.default_rng(530013+len(ps));n=len(ps)
    c=np.zeros((1+19999+4999,n))
    for t in np.unique(b):
        ids=np.flatnonzero(b==t);k=len(ids);w=k/n
        a=ids[ps[ids]];d=ids[~ps[ids]];h=len(a)
        assert 0<h<k
        print(t,h,k-h)
        c[0,a]=w/h;c[0,d]=-w/(k-h)
        perm=rng.random((19999,k)).argsort(1)
        c[1:20000,ids]=w*np.where(perm<h,1/h,-1/(k-h))
        for ix,sign in [(a,1),(d,-1)]:
            c[20000:,ix]=sign*w*rng.multinomial(len(ix),np.ones(len(ix))/len(ix),4999)/len(ix)
    assert np.max(abs(c.sum(1)))<1e-10
    return c
def main():
    fetch()
    a=np.load(B/'payload/frozen_source.npz')
    data={e:sample(e) for e in ['306437','121212']}
    common=set.intersection(*(set(x[-1]) for x in data.values()))
    modules={r.module:r.genes.split() for r in pd.read_csv('code/modules.csv').itertuples()}
    markers=set(sum(modules.values(),[]))&common
    rows=[];checks=[];batchrows=[]
    for e,(ps,b,z,lookup) in data.items():
        w=contrast(ps,b)
        def diff(v):
            q=np.log2(z+v);return q[:len(ps)]-q[len(ps):]
        x=diff(.5);x1=diff(1)
        def summarize(u,name,count,**k):
            s=w@u;lo,hi=np.quantile(s[20000:],[.025,.975])
            for t in np.unique(b):
                batchrows.append(dict(study=e,variable=name,batch=t,nP=sum(ps&(b==t)),nA=sum(~ps&(b==t)),contrast=u[ps&(b==t)].mean()-u[~ps&(b==t)].mean()))
            return dict(study=e,variable=name,nP=sum(ps),nA=sum(~ps),genes=count,ps=w[0].clip(min=0)@u,ad=-w[0].clip(max=0)@u,contrast=s[0],low=lo,high=hi,**k)
        for name,genes in modules.items():
            ids=[lookup[g] for g in genes if g in common]
            u=x[:,ids].mean(1);v=w@u
            drop=w[0]@((u[:,None]*len(ids)-x[:,ids])/(len(ids)-1))
            rows.append(summarize(u,name,len(ids),missing=' '.join(sorted(set(genes)-common)),p=(1+sum(abs(v[1:20000])>=abs(v[0])-1e-12))/20000,alt=w[0]@x1[:,ids].mean(1),minDrop=min(drop),maxDrop=max(drop)))
        for drop in [False,True]:
            j=[l for l,g in enumerate(a['symbol']) if a['unique'][l] and g in common and not (drop and g in markers)]
            signed=x[:,[lookup[g] for g in a['symbol'][j]]]*a['sg'][j]
            for name,u in [('aligned',signed.mean(1)),('fraction',(signed>0).mean(1)),('absolute',abs(signed).mean(1)),('opposed',np.maximum(-signed,0).mean(1)),('concordant',np.maximum(signed,0).mean(1))]:
                checks.append(summarize(u,name+('_omit' if drop else ''),len(j)))
    u=pd.DataFrame(rows).sort_values('p')
    u['holm']=(u.p*np.arange(12,0,-1)).cummax().clip(upper=1)
    save(u,'modules');save(checks,'alignment');save(batchrows,'batches')
    print(u.round(4).to_string(index=False));print(pd.DataFrame(checks).round(4).to_string(index=False))
    m=np.load(B/'replay/casemix.npz')
    mask=np.isin(a['symbol'][m['si']],list(markers))
    layout=pd.read_csv(B/'expected/mix_draws.csv')
    out=[]
    for draw,d in layout.groupby('draw'):
        def get(r):
            f=d[d.psoriasis==r].iloc[0];y=m['y'+str(int(f.code))].astype(float)
            assert abs(y.mean()-f.meanY)<1e-11
            return y
        gap=get(12)-get(0)
        out.append(dict(draw=draw,genes=len(mask),markers=sum(mask),gap=gap.mean(),marker=(gap*mask).mean(),remainder=(gap*~mask).mean(),bound=mask.mean()))
    save(out,'marker_partition');print(pd.DataFrame(out).mean())
if __name__=='__main__':main()