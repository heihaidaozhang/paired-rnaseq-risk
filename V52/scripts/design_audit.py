"""Audit masks, one-to-one support and randomization without outcome values.
Use packaged row-level annotations and a fixed source list. No external downloads.
"""
from pathlib import Path as P
from collections import Counter
from itertools import combinations
import numpy as np,pandas as pd,sys,hashlib
from pairing import cohorts
from score import TOL
from markers43 import ref,genes,randomgenes
import swaps
def main():
 packaged=P('payload/labels.npz').exists()
 if packaged:
    labels=np.load('payload/labels.npz')
    snames=labels['154200']
    chosen=np.loadtxt('payload/source_list.tsv',skiprows=1,dtype=int)[:,0]-1
 else:
    labels={f.stem[6:]:np.load(f) for f in P('work').glob('symbol*.npy')}
    snames=pd.read_csv('geo/GSE154200_countMat.txt.gz',sep='\t',keep_default_na=False,usecols=[0]).iloc[:,0].astype(str).to_numpy(dtype='U')
    labels['154200']=snames;chosen=np.load('source/frozen_predictions.npz')['ix']
 masks=set(ref)|set(genes)|set(randomgenes())
 assert len(masks)==104 and len(chosen)==5141 and len(set(chosen))==5141
 src=Counter(snames)
 files=set();stats=[];total=0
 for e in ['154200']+cohorts+swaps.studies:
    n,m=map(int,P('ext/'+e+'.cfg').read_text().split()[2:4])
    rows=labels[e];assert len(rows)==m
    mask=[k+1 for k,g in enumerate(rows) if g in masks]
    assert np.array_equal(mask,np.loadtxt(f'exclude{e}.txt',int))
    mapped=0
    if e in swaps.studies:
        index=Counter(rows)
        lookup={g:k for k,g in enumerate(rows) if g and index[g]==1}
        match=[(j,lookup[snames[i]]) for j,i in enumerate(chosen) if src[snames[i]]==1 and snames[i] in lookup]
        mapped=len(match)
        f=np.load(f'work/map{e}.npz')
        assert match==list(zip(f['si'],f['ti']))
        assert not any(t+1 in mask for j,t in match)
        if packaged:
            x=pd.read_csv(f'payload/annotation/{e}.tsv',sep='\t',keep_default_na=False)
            assert np.array_equal(x.resolved_name,snames[chosen[f['si']]])
    if e!='154200':
        design=np.load(f'work/design{e}.npz')
        rng=np.random.default_rng([51,int(e),0])
    def jobs(stage):
        path=P('ext')/(stage+e+'.txt')
        out={}
        for line in path.read_text().splitlines():
            name,*v=line.split()
            v=tuple(int(i)-1 for i in v)
            assert v==tuple(sorted(set(v))) and 0<=min(v)<=max(v)<n and name not in out
            assert len(v)==(18 if 'P' in name and 'Y' not in name else 12)
            out[name]=v
        files.add(path)
        return out
    def take(t,key,ids):
        assert t.pop(key)==tuple(sorted(ids)),(e,key)
    count=0
    if e in cohorts:
        seq=rng.permutation(n);D=seq[:12];pool=seq[12:];A=design['A']
        assert np.array_equal(np.r_[D,pool[96:]],np.r_[design['D'],design['unused']])
        check=[pool[:96]]+[rng.permutation(pool)[:96] for _ in range(7)]
        assert np.array_equal(np.array(check).reshape(8,8,12),A)
        gen=np.random.default_rng([51,int(e),12])
        X=np.array([gen.permutation(n)[:108].reshape(9,12) for _ in range(24)])
        assert np.array_equal(X,design['redraw'])
        def one(data):
            vals=jobs(data);N=len(vals)
            if data=='main':take(vals,'0D',D)
            if data in ('finite','precise'):
                seed,num=([52,int(e),2],32) if data=='finite' else ([52,int(e),128,3],128)
                g=np.random.default_rng(seed);rest=np.sort(pool)
                samples=[(D,g.permutation(rest)[:96].reshape(8,12)) for _ in range(num)]
            elif data=='redraw':samples=[(x[0],x[1:]) for x in X]
            else:samples=[(D,x) for x in A]
            for j,(d,v) in enumerate(samples):
                assert len(np.unique(np.r_[d,v.ravel()]))==108
                if data=='redraw':take(vals,str(j)+'D',d)
                for k,ls in enumerate(v):
                    take(vals,f'{j}P{k}',np.r_[d,ls[:6]])
                    take(vals,f'{j}Y{k}',ls)
            assert not vals
            return N
        for s in ['main','redraw']:count+=one(s)
        if e in ('177040','137143','141221'):count+=one('finite')+one('precise')
        v=jobs('influ');count+=len(v)
        for i in range(96):
            alt=pool[:96].copy();alt[i]=pool[96]
            assert len(np.unique(np.r_[D,alt]))==108
            j,k=divmod(i,12);row=alt[j*12:(j+1)*12]
            if k<6:take(v,f'{i}P{j}',np.r_[D,row[:6]])
            take(v,f'{i}Y{j}',row)
        assert not v
    elif e=='154200':
        v=jobs('hist');count=len(v)
        d=set(v['D']);allY=set()
        for i in range(14):
            u=set(v['P'+str(i)]);y=set(v['Y'+str(i)])
            assert not ((d|allY)&y) and d<=u and (u-d)<=y
            allY|=y
        assert len(allY)==168 and count==29
    else:
        v=jobs('bridge');count+=len(v)
        for arm in design.files:
            sub=arm if e=='306437' else ''
            a=design[arm];pool=np.unique(a)
            assert len(pool)==({'M':33,'P':20,'A':13}[sub] if sub else n)
            g=np.random.default_rng([51,int(e),0])
            for j,r in enumerate(a):
                want=g.permutation(pool)[:r.size]
                assert np.array_equal(r.ravel(),want)
                for k,ls in enumerate(r):take(v,f'{sub}{j}Y{k}',ls)
        assert not v
        if e=='306437':
            assert set(design['P'].ravel()).isdisjoint(set(design['A'].ravel()))
            v=jobs('mix');count+=len(v)
            path=P('expected/mix_layout.csv') if packaged else P('results/mix_layout.csv')
            df=pd.read_csv(path)
            assert len(v)==len(set(v.values()))==301 and len(df)==325
            ps=set(design['P'].ravel())
            for r in df.itertuples():assert len(ps&set(v[str(r.code)+'Y']))==max(0,r.psoriasis)
            for j,x in df[df.psoriasis>=0].groupby('draw'):
                codes=x.sort_values('psoriasis').code
                assert len(codes)==13
                panels=[set(v[str(c)+'Y']) for c in codes]
                assert all(len(a^b)==2 for a,b in zip(panels,panels[1:]))
        v=jobs('swap');count+=len(v)
        for tag,u in swaps.layout(e)[0]:take(v,tag,u)
        assert not v
    total+=count
    stats.append(dict(study=e,eligible=n,features=m,named=sum(rows!=''),maskRows=len(mask),mappedRows=mapped,requestedFits=count))
 assert files==set(P('ext').glob('*.txt'))
 assert total==29+645+2040+720+312+301+1536+2496+6144,total
 P('checks').mkdir(exist_ok=True)
 pd.DataFrame(stats).to_csv('checks/design_audit.csv',index=False,lineterminator='\n')
 print('Verified masks and designs in',len(files),'job files with',total,'scheduled fits')
if __name__=='__main__':main()
