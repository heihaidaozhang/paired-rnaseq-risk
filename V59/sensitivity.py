"""Post hoc checks. Conditional rank association and cost robustness, separate from prospective results."""
from biology59 import *
import pandas as pd
def conditional(x,y,c):
    z=rankdata(c,axis=0)
    A=np.column_stack([np.ones(len(z)),z])
    b=rankdata(np.c_[x,y],axis=0)
    r=b-A@np.linalg.lstsq(A,b,rcond=None)[0]
    return np.corrcoef(r.T)[0,1]
def bio():
    es=['197056','268958','145092','287022','145091','132195']
    q=sorted(set.intersection(*(set(mapping(e)) for e in es)))
    controls=set(' '.join(SETS.values()).split())|set(IL)
    candidates=set(q)-controls
    ii=[j for j,g in enumerate(F['symbol']) if F['unique'][j] and g in candidates]
    records=[]
    for e in es:
        u=mapping(e);n,d=n_d(e)
        x=np.fromfile(inputs(e)[0]/(e+'.bin'),dtype='<f8' if e.startswith('14509') else '<i4').reshape(2*n,d).astype(float)
        den=x[:,[u[g] for g in q]].sum(1)
        def pair(gs):
            a=np.log2(1e6*x[:,[u[g] for g in gs]]/den[:,None]+.5)
            return a[:n]-a[n:]
        z={k:pair([g for g in s.split() if g in q]).mean(1) for k,s in SETS.items()}
        agreement=(np.sign(pair(F['symbol'][ii]))*F['sg'][ii]+1).mean(1)/2
        c=np.column_stack([z['epidermal'],np.log2(den[:n]/den[n:])])
        t=z['Tcell']
        rng=np.random.default_rng(591000+int(e))
        br=[conditional(t[j],agreement[j],c[j]) for j in rng.integers(n,size=(2000,n))]
        lo,hi=ci(br)
        records.append(dict(study=e,n=n,shared=len(q),outside_genes=len(ii),markers=' '.join(g for g in SETS['Tcell'].split() if g in q),
            agreement=agreement.mean(),tcell=t.mean(),raw=rho(t,agreement),conditional=conditional(t,agreement,c),low=lo,high=hi))
    save(records,'results/partial.csv')
def bounds():
    c=pd.read_csv('results/choices.csv').query('assignment<=12')
    rows=[]
    for (e,ep,l),d in c.groupby(['study','endpoint','loss']):
        w=d.pivot(index='assignment',columns='rule',values='value')
        for k in ['guide6','guide12']:
            t=d[d.rule==k].sort_values('assignment').main.values==0
            H=w.AlwaysMain-w.AlwaysGene
            g=(H*t).mean();h=(H*(~t)).mean()
            profit=min(g,-h)
            assert abs(profit-(min(w.AlwaysGene.mean(),w.AlwaysMain.mean())-w[k].mean()))<1e-10
            rows.append(dict(study=e,loss=l,endpoint=ep,rule=k,switch=t.sum(),g=g,h=h,advantage=profit,
                 charge_per_pair=profit/(6 if k=='guide6' else 12),radius=max(0,profit)))
    save(rows,'results/sign_budget.csv')
if __name__=='__main__':bounds();bio()
