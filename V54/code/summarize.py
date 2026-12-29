from pathlib import Path as P
import pandas as pd,numpy as np
NEW=['197056','157194','268958']
def combine(root):
    rows=[]
    for p in sorted(root.glob("scores*.csv")):
        x=pd.read_csv(p,dtype={'study':str})
        x['study']=x.study.str.removeprefix("A")
        assert x.draw.nunique()==24
        assert np.allclose(x.bias,x.forecast-x.observed) and (x.mae>=abs(x.bias)-1e-9).all()
        rows.append(x)
    a=pd.concat(rows,ignore_index=True)
    assert len(a)==2952 and not a.duplicated(['study','draw','method']).any()
    cols=['observed','forecast','bias','brier','mae','auc']
    a['joint']=False
    for k in ['Frozen','Main','Gene']:
        b=a[a.method==k][['study','draw','brier','mae']].rename(columns={'brier':'b'+k,'mae':'m'+k})
        a=a.merge(b,on=['study','draw'],how='left',validate='many_to_one')
        for c in ['brier','mae']:a[c[0]+k]=a[c]-a[c[0]+k]
        a['both'+k]=(a['b'+k]<0)&(a['m'+k]<0)
        cols += ['b'+k,'m'+k,'both'+k]
    a['joint']=a.bothMain&a.bothGene
    cols+=['joint']
    out=[]
    for s in [1,24]:
        u=a[a.draw<=s]
        df=u.groupby(['study','method'])[cols].mean().reset_index()
        d=df[df.study.isin(NEW)].groupby('method')[cols].mean().reset_index()
        d['study']='macro3'
        out.append(pd.concat([df,d]).assign(draws=s))
    return pd.concat(out,ignore_index=True).round(11)
if __name__=='__main__':
    combine(P('results')).to_csv('results/aggregate.csv',index=False,lineterminator='\n')
