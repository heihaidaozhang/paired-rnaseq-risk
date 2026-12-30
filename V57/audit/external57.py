"""Verify the two reciprocal and two local new tasks after fitting."""
from functools import lru_cache
import argparse
import check57 as ck
import numpy as np
ROOT=ck.ROOT
N={'249027':15,'213761':14,'147704':24,'300278':24}
AUX={'249027':'213761','213761':'249027'}
B=ROOT/'private/new'
@lru_cache(None)
def read(e):
    names=ROOT/'frozen_importers/inputs'
    n,d=map(int,(names/(e+'.cfg')).read_text().split()[2:4])
    assert n==N[e]
    labels=np.load(names/(e+'.npy')).tolist()
    cnt=ck.Counter(labels)
    keep={g:i for i,g in enumerate(labels) if g and cnt[g]==1}
    x=np.fromfile(names/(e+'.bin'),dtype='<i4').reshape(2,n,d)
    mask=[i for i,g in enumerate(labels) if g in ck.RESERVED]
    assert [i+1 for i in mask]==[int(a) for a in (B/f'exclude{e}.txt').read_text().split()]
    perm=np.random.default_rng(int(e)+570000)
    assignments=np.array([perm.permutation(n) for i in range(12)])
    assert len(labels)==d and x.min()>=0
    return x,mask,assignments,keep
def case(e):
    a=AUX.get(e,e)
    C,mask,p,keep=read(e)
    X,_,aux,other=read(a)
    symbols=set(keep)&set(other)
    ids=np.asarray([i for i,g in enumerate(ck.F['symbol']) if ck.F['unique'][i] and g in symbols])
    assert len(ids)>=2571
    test=np.array([keep[g] for g in ck.F['symbol'][ids]])
    train=np.array([other[g] for g in ck.F['symbol'][ids]])
    markers=np.array([other[m] for m in ck.MARKERS if m in other])
    seq=np.hstack([aux[:,:6],p[:,6:18] if e==a else p[:,:12]])
    def prepare(u):
        assert len(set(u[:6]))==6 and len(set(u[6:]))==12
        assert a!=e or not set(u[:6])&set(u[6:])
        return ck.forecasts(X,u[:6],ids,train,markers,False)
    def role(row,u):
        del row['cohort'];del row['disjoint']
        return {**row,'auxiliary':a}
    return C,ids,test,mask,seq,prepare,role
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions required')
    ap=argparse.ArgumentParser()
    ap.add_argument('--preflight',action='store_true')
    ck.execute('external',ROOT/'additional',ROOT/'external',B,N,case,ap.parse_args().preflight)
