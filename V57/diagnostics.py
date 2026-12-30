"""Reproduce descriptive counts. The sign-symmetric check was added after seeing historical results."""
from pathlib import Path as P
import pandas as pd,numpy as np
ids=[197056,268958,157194,330551,193309,151243,155176,311770,249027,213761,147704,300278]
def read(f):
    root=P('.') if P('additional/summary.csv').is_file() else P('expected')
    return pd.concat([pd.read_csv(root/d/(f+'.csv')) for d in ['results','additional']],ignore_index=True)
def select(f,scope='first'):
    return f[(f.method=='Main')&(f.endpoint=='QL')&(f.scope==scope)].set_index('study').loc[ids]
if __name__=='__main__':
    t=read('contrasts').query('method=="Main" and endpoint=="QL" and assignment<=12')
    b=read('bounds').query('endpoint=="QL" and assignment<=12')
    f=t.merge(b,on=['study','assignment','disjoint','endpoint'],validate='one_to_one')
    s=read('scores').query('method=="Gene" and assignment<=12')
    g=read('contrasts').query('method=="SafeGene" and assignment<=12')
    eps=1e-10
    for arm,studies in [('Extension',ids[:8]),('Transfer',ids[8:10]),('Stress',ids[10:]),('Combined',ids)]:
        for n in [1,12]:
            def sl(x):return x[x.study.isin(studies)&(x.assignment<=n)]
            x=sl(f);y=sl(s);z=sl(g)
            assert (x.b_count_width+eps>=x.b_overlap_width).all()
            print(arm,n,len(x),'reversal,strict,opposite,flipB,flipA,gain',x[['reverse','strict','opposite','flipB','flipA','predicted_gain']].sum().to_list())
            print('rises, gains on rises, rate dominates',sum(x.yield12>x.yield6),sum((x.yield12>x.yield6)&(x.predicted_gain==1)),sum(abs(x.rate_term)>abs(x.alignment)))
            print('coverage A,B,full',y.groupby('role').covered.sum().to_list(),'moved, dual win, dual loss',sum(y[y.role=='full'].moved),sum(z[['db12','da12']].max(axis=1)<-eps),sum(z[['db12','da12']].min(axis=1)>eps))
            print('width count, median contraction',sum(x.b_count_width>eps),np.median((1-x.b_overlap_width/x.b_count_width)[x.b_count_width>eps]))
            for key in ['count','overlap']:
                # Opposite direction requires the lower endpoint to be positive.
                r=(x.opposite==1)&(x['b_'+key+'_min']>eps)
                print(key,'forced forward, forced opposite',sum(x[key+'_forced']),sum(r))
    print(select(read('summary'),'first').round(5).to_string())
    print(select(read('summary'),'repeat').round(5).to_string())
