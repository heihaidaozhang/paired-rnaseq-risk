"""Exploratory analysis across the four psoriasis applications after scoring."""
from model58 import *
from biology.analyze import E,P as pigment,REF
def tissue():
    groups=OLD[:2]+['145092','287022']
    shared=sorted(set.intersection(*(set(mapping(e)) for e in groups)))
    eligible=set(shared)-set(IL+REF+pigment)
    genes=[i for i,g in enumerate(F['symbol']) if F['unique'][i] and g in eligible]
    out=[]
    for e in groups:
        n,d=n_d(e)
        x=np.fromfile(inputs(e)[0]/(e+'.bin'),dtype='<f8' if e=='145092' else '<i4').reshape(2*n,d).astype(float)
        u=mapping(e)
        def pair(g):
            z=np.log2(x[:,[u[j] for j in g]]*1e6/x[:,[u[j] for j in shared]].sum(1,keepdims=True)+.5)
            return z[:n]-z[n:]
        epi=pair(E).mean(1)
        a=(np.sign(pair(F['symbol'][genes]))*F['sg'][genes]+1).mean(1)/2
        h=np.random.default_rng(int(e)+580).integers(0,n,(10000,n))
        v=dict(study=e,pairs=n,shared=len(shared),genes=len(genes),positive=int((epi>0).sum()))
        for name,y in [('epidermal',epi),('agreement',a)]:
            low,high=np.quantile(y[h].mean(1),[.025,.975])
            v.update({name:y.mean(),name+'_low':low,name+'_high':high})
        out.append(v)
    save(out,'additional/tissue.csv')
    z=[]
    for r in rows('external'):
        if r.m!=32:continue
        p=matrix(r.target)[0]
        ii=domain(r.study)[1]
        z.append(dict(study=r.study,assignment=r.assignment,m=r.m,min_q=p.min(),all_calls=int(sum(p<=.05)),panel_calls=int(sum(p[ii]<=.05)),concordant=int(labels(r)['QL'].sum())))
    save(z,'additional/native_checks.csv')
    g=pd.read_csv('additional/guide.csv')
    save(pd.concat([g[g.assignment>=j].groupby(['study','loss','rule']).agg(n=('regret','size'),mean=('regret','mean'),wrong=('wrong','sum')).reset_index().assign(start=j) for j in [1,2]]),'additional/selection.csv')
if __name__=='__main__':tissue()
