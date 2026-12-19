"""Linearized participant bootstrap of risk gain. Does not repeat differential expression fits."""
from analysis50 import *
from outer import root,series
from external import new
def build():
    for e in series+new:
        path=root if e in series else Path('.')
        n=int((path/'ext'/f'{e}.cfg').read_text().split()[2])
        z=np.load(path/f'layout{e}.npz')
        np.savez_compressed(cache/f'ordering{e}.npz',n=n,D=z['D'],A=z['A'])
def main():
    df=pd.read_csv(cache/'blocks.csv',dtype={'study':str})
    rows=[]
    for e in series+new:
        z=np.load(cache/f'ordering{e}.npz')
        f=df[(df.study==e)&(df.role!='redraw')&(df.alpha==.05)&(df.endpoint=='edgeR')]
        if f.rows.max()==0:continue
        J,m,_=z['A'].shape
        assert J==len(f)
        delta=np.zeros((J,int(z['n'])))
        g=[]
        for j,(_,row) in enumerate(f.iterrows()):
            p=row[[f'p{i}' for i in range(m)]].to_numpy(float)
            y=row[[f'y{i}' for i in range(m)]].to_numpy(float)
            g.append(direct(p,y,2))
            for i,ix in enumerate(z['A'][j]):
                delta[j,ix]=direct(np.delete(p,i),np.delete(y,i),2)-g[-1]
        delta=np.delete(delta,z['D'],axis=1)
        assert np.max(abs(delta.sum(1)))<1.e-10
        n=delta.shape[1];mu=np.mean(g)
        pseudo=-(n-1)*delta.mean(0)
        rng=np.random.default_rng([50,int(e),88])
        x=pseudo[rng.integers(n,size=(4999,n))]
        b=x.mean(1);s=x.std(1,ddof=1)/np.sqrt(n)
        se=pseudo.std(ddof=1)/np.sqrt(n)
        jack=(n-1)*np.mean(delta.mean(0)**2)
        assert abs(se**2-jack)<1e-12
        lo,hi=mu+np.quantile(b,[.025,.975])
        if (s>1e-15).mean()>=.9:
            q=b[s>1e-15]/s[s>1e-15]
            tl,th=mu-se*np.quantile(q,[.975,.025])
        else:tl=th=np.nan
        adj=jack-(n-1)*delta.var(0,ddof=1).mean()/J
        rows.append(dict(study=e,postDiscovery=n,estimate=mu,linearSE=se,percentileLow=lo,percentileHigh=hi,bootstrapTLow=tl,bootstrapTHigh=th,untruncatedComponent=adj,MCse=np.std(g,ddof=1)/np.sqrt(J)))
    save('linearized',rows)
if __name__=='__main__':
    if '--build' in __import__('sys').argv:build()
    main()

