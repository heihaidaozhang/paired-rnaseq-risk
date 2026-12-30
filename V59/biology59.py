"""Expression heterogeneity in the five planned applications. No outcomes used."""
from model58 import *
from scipy.stats import rankdata
SETS={'epidermal':'IL36G DEFB4A S100A7 S100A8 S100A9 PI3','pigment':'TYRP1 PMEL DCT TYR MLANA',
      'reference':'RPLP0 RPL13A RPS18 PPIA TBP HPRT1 GUSB YWHAZ','Tcell':'CD3D CD3E CD3G CD247 TRAC LCK'}
def rho(x,y):
    a=rankdata(x,axis=-1);b=rankdata(y,axis=-1)
    a-=a.mean(-1,keepdims=True);b-=b.mean(-1,keepdims=True)
    return (a*b).sum(-1)/np.sqrt((a*a).sum(-1)*(b*b).sum(-1))
def ci(x):return np.nanquantile(x,[.025,.975])
def analyze():
    groups=['197056','268958','145092','287022','145091']
    shared=sorted(set.intersection(*(set(mapping(e)) for e in groups)))
    panels={k:[i for i in v.split() if i in shared] for k,v in SETS.items()}
    candidate=set(shared)-set(' '.join(SETS.values()).split())-set(IL)
    genes=[i for i,g in enumerate(F['symbol']) if F['unique'][i] and g in candidate]
    out=[];assoc=[]
    for e in groups:
        n,d=n_d(e)
        x=np.fromfile(inputs(e)[0]/(e+'.bin'),dtype='<f8' if e.startswith('14509') else '<i4').reshape(2*n,d).astype(float)
        u=mapping(e)
        den=x[:,[u[j] for j in shared]].sum(1,keepdims=True)
        def pair(g):
            z=np.log2(x[:,[u[j] for j in g]]*1e6/den+.5)
            return z[:n]-z[n:]
        t={k:pair(g).mean(1) for k,g in panels.items()}
        a=(np.sign(pair(F['symbol'][genes]))*F['sg'][genes]+1).mean(1)/2
        h=np.random.default_rng(int(e)+5900).integers(0,n,(10000,n))
        v=dict(study=e,pairs=n,shared=len(shared),genes=len(genes))
        for name,y in [('agreement',a),*t.items()]:
            low,high=ci(y[h].mean(1))
            v.update({name:y.mean(),name+'_low':low,name+'_high':high})
        out.append(v)
        for k,z in t.items():
            for adj in ([0,1] if k!='reference' else [0]):
                g=z-adj*t['reference']
                lo,hi=ci(rho(g[h],a[h]))
                assoc.append(dict(study=e,panel=k,markers=' '.join(panels[k]),adjusted=adj,mean=g.mean(),rho=rho(g,a),lower=lo,upper=hi))
    save(out,'results/biology.csv');save(assoc,'results/association.csv')
if __name__=='__main__':analyze()
