"""Post hoc. Separate discovery cutoff and validation cutoff on the same draws."""
from outer import *
from analysis50 import scores,cache,out,save
import pandas as pd
def build():
    roster=pd.read_csv(cache/'blocks.csv')
    roster=roster.query("role=='redraw' and endpoint=='edgeR'")
    rows=[]
    for e in series:
        src=np.load('redraw'+e+'.npz')['source']
        for j,refs in enumerate(src):
            r=roster[(roster.study==int(e)) & (roster.draw==j+1)]
            if r.rows.min()==0:continue
            discovery=fit(e,j+1)
            panels=[fit(e,i,root) for i in refs]
            for a in r.itertuples():
                ix=ids(e,discovery,a.alpha)
                assert len(ix)==a.rows
                for b in [.01,.05,.10]:
                    y=np.array([np.mean((z[0,ix]<=b)&(discovery[1,ix]*z[1,ix]>0)) for z in panels])
                    rows.append(dict(study=int(e),draw=j+1,selection=a.alpha,validation=b,**{f'y{i}':v for i,v in enumerate(y)}))
    pd.DataFrame(rows).to_csv(cache/'crossed.csv',index=False)
def main():
    roster=pd.read_csv(cache/'blocks.csv').query("role=='redraw' and endpoint=='edgeR'").set_index(['study','draw','alpha'])
    baseline=pd.read_csv(out/'loss.csv').query("role=='redraw' and endpoint=='edgeR'").set_index(['study','draw','alpha'])
    rows=[]
    for _,a in pd.read_csv(cache/'crossed.csv').iterrows():
        key=(int(a.study),int(a.draw),a.selection)
        r=roster.loc[key]
        p=np.array([r[f'p{i}'] for i in range(8)])
        y=np.array([a[f'y{i}'] for i in range(8)])
        if a.selection==a.validation:
            np.testing.assert_allclose(y,[r[f'y{i}'] for i in range(8)],rtol=0,atol=1e-14)
        s=scores(p,y)
        if a.selection==a.validation:assert abs(s['gain']-baseline.loc[key,'gain'])<1e-13
        rows.append(dict(study=key[0],draw=key[1],selection=key[2],validation=a.validation,meanY=y.mean(),meanP=p.mean(),gain=s['gain'],win=s['gain']>1e-14,loss=s['gain']< -1e-14))
    save('crossed_draw',rows)
    f=pd.DataFrame(rows)
    assert (f.groupby(['study','draw']).size()==9).all()
    agg=f.groupby(['study','selection','validation']).agg(draws=('draw','size'),wins=('win','sum'),losses=('loss','sum'),gain=('gain','mean'),meanP=('meanP','mean'),meanY=('meanY','mean'))
    agg.to_csv(out/'crossed_mean.csv')
    print(agg.loc[201284].round(6).to_string())
if __name__=='__main__':
    if '--build' in sys.argv:build()
    main()

