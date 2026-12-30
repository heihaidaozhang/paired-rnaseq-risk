"""Exact sensitivity to changing the frequency of study settings.
For the archived analysis run with --input PATH_TO_V59_EXPECTED --out CSV_PATH.
Positive gains favour the proposed rule. All rate errors use fractions.
"""
from pathlib import Path
import argparse
import numpy as np


def _move(d, p, rho):
    """One contrast. Transport mass from large gains to a smallest gain."""
    q=p.copy()
    j=int(d.argmin())
    margin=float(p @ d)
    radius=0. if margin<=0 else float('inf')
    moved=0.
    for i in np.argsort(-d,kind='stable'):
        slope=d[i]-d[j]
        if slope==0:
            break
        if margin>0 and margin<=p[i]*slope:
            radius=moved+margin/slope
        margin-=p[i]*slope
        z=min(p[i],max(0.,rho-moved))
        q[i]-=z
        q[j]+=z
        moved+=p[i]
    if d[j]>0:
        radius=float('inf')
    elif d[j]==0 and not np.isfinite(radius):
        radius=moved
    return float(q @ d),min(radius,1.) if np.isfinite(radius) else radius,q


def certificate(gains,weights=None,rho=0.):
    """Gains[study,control,loss], bounded unpriced contrasts in [-1,1].
    Returns a witness at rho, the first radius losing strict joint benefit
    and the contamination threshold at rho. Infinite radius means unbreakable
    by redistributing mass on this support. Zero means no strict benefit now.
    """
    g=np.asarray(gains,dtype=float)
    if g.ndim!=3 or min(g.shape)<1 or not np.isfinite(g).all() or abs(g).max()>1:
        raise ValueError('supply finite 3D bounded contrasts')
    n,b,l=g.shape
    p=np.full(n,1./n) if weights is None else np.asarray(weights,dtype=float)
    if p.shape!=(n,) or not np.all(np.isfinite(p)) or p.min()<0 or abs(p.sum()-1)>1e-10:
        raise ValueError('invalid study weights')
    if not 0<=rho<=1:
        raise ValueError('invalid radius')
    p=p/p.sum()
    vals=[_move(d,p,rho) for d in g.reshape(n,-1).T]
    k=min(range(len(vals)),key=lambda j:vals[j][0])
    m,_,q=vals[k]
    h=min(range(len(vals)),key=lambda j:vals[j][1])
    return dict(margin=m,weights=q,radius=vals[h][1],
                contamination=0. if m<=0 else m/(1.+m),
                binding=divmod(k,l),fragile=divmod(h,l) if np.isfinite(vals[h][1]) else None)


def rules(root,ep='QL'):
    """Read archived assignment summaries and reconstruct decisions."""
    import pandas as pd
    root=Path(root)
    sc=pd.read_csv(root/'scores.csv')
    sc=sc[(sc.assignment<=12)&(sc.endpoint==ep)]
    pol=pd.read_csv(root/'policies.csv')
    pol=pol[(pol.scope=='mean')&(pol.endpoint==ep)]
    col=['brier','mae']
    fixed=['Main','MainCal','QLPlus','VoomPlus']
    labels=fixed+['old6','old12','pair6','pair12']+['joint'+str(r)+'_'+str(w) for r in [6,12] for w in [.5,1,2]]
    out={}
    for study,rows in sc.groupby('study'):
        def costs(role):
            p=rows[rows.role==role].set_index(['assignment','model'])[col]
            y=p.reindex(pd.MultiIndex.from_product([range(1,13),fixed])).to_numpy()
            if not np.isfinite(y).all():raise ValueError('incomplete data for '+str(study))
            return y.reshape(12,len(fixed),2)
        t=costs('full')
        x=dict(zip(fixed,t.mean(0)))
        for r in [6,12]:
            old=pol[(pol.study==study)&(pol.rule=='guide'+str(r))].set_index('loss')
            x['old'+str(r)]=old.loc[col,'loss_mean'].to_numpy()
            c=costs('guide'+str(r))
            x['pair'+str(r)]=np.where(c[:,3,:]-c[:,0,:]<-1e-10,t[:,3,:],t[:,0,:]).mean(0)
            for w in [.5,1,2]:
                regret=((c-c.min(1,keepdims=True))*np.array([1.,w])).max(2)
                first=(regret<=regret.min(1,keepdims=True)+1e-10).argmax(1)
                x['joint'+str(r)+'_'+str(w)]=t[np.arange(12),first,:].mean(0)
        out[int(study)]=np.stack([x[k] for k in labels])
    if set(out)!={145091,145092,197056,268958,287022}:raise ValueError('expected five legacy groups')
    return labels,out


def report(root,outfile):
    import pandas as pd
    records=[]
    for ep in ['QL','Voom','Effect']:
        lab,S=rules(root,ep)
        studies={'PSORT':(S[145091]+S[145092])/2,'ARROW':S[197056],'ESPRIT':S[268958],'ObePso-S':S[287022]}
        skin={k:v for k,v in studies.items() if k!='ObePso-S'}
        configs={'skin':skin,'all':studies,'five_groups':{str(k):v for k,v in S.items()}}
        for basis in ['skin','all']:
            for k in configs[basis]:
                configs[basis+'_without_'+k]={i:v for i,v in configs[basis].items() if i!=k}
        for key,v in configs.items():
            cube=np.stack(list(v.values()))
            def nm(t):return '/'.join(t)
            for a in ['VoomPlus',*lab[4:]]:
                for b in [['Main'],['MainCal'],['QLPlus']]+([['VoomPlus'],lab[:4]] if a!='VoomPlus' else [lab[:3]]):
                    x=cube[:,lab.index(a),:]
                    y=cube[:,[lab.index(k) for k in b],:]
                    g=y-x[:,None,:]
                    means=g.mean(axis=0).min(axis=0)
                    row=dict(endpoint=ep,scenario=key,policy=a,controls=nm(b),groups=len(v),
                        brier=x[:,0].mean(),mae=x[:,1].mean(),gain_B=means[0],gain_A=means[1],
                        wins_B=int((g[:,:,0].min(1)>1e-10).sum()),wins_A=int((g[:,:,1].min(1)>1e-10).sum()),
                        wins_both=int((g.min((1,2))>1e-10).sum()))
                    for suffix,arr in [('B',g[:,:,:1]),('A',g[:,:,1:]),('joint',g)]:
                        c=certificate(arr)
                        row['tv_'+suffix]=c['radius']
                    row['off_support']=c['contamination']
                    m=certificate(g,rho=.10)
                    row['margin_tv10']=m['margin']
                    row['limiting_tv10']=b[m['binding'][0]]+'/'+['B','A'][m['binding'][1]]
                    row['weights_tv10']='|'.join(k+'='+format(t,'.8g') for k,t in zip(v,m['weights']))
                    r=6 if '6' in a else (0 if a=='VoomPlus' else 12)
                    row['extra']=r
                    for j,k in enumerate(['B','A']):
                        row['per_pair_'+k]=means[j]/r if r else None
                    records.append(row)
    pd.DataFrame(records).to_csv(outfile,index=False,float_format='%.10g',lineterminator='\n')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',required=True)
    parser.add_argument('--out',required=True)
    args=parser.parse_args()
    report(args.input,args.out)
