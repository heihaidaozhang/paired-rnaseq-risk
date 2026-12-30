"""Conditional summaries. An arithmetic pass cannot establish eligibility."""
from pathlib import Path as P
import pandas as pd,numpy as np,sys,json
def summarise(path,out):
    path=P(path);out=P(out)
    sc=pd.read_csv(path/'scores.csv')
    dc=pd.read_csv(path/'decisions.csv')
    sw=pd.read_csv(path/'switch.csv')
    study,=sc.study.unique()
    meta=json.loads((path/'inputs.json').read_text(encoding='utf8'))
    full=meta['n']>=30
    assert full==('guide12' in set(sc.role)) and int(meta['study'])==study
    assert not sc.duplicated(['assignment','endpoint','role','model']).any()
    assert set(sc.endpoint)=={'QL','Effect','Voom'}
    assert set(sc.assignment)==set(range(1,13+max(0,meta['n']//30-1)))
    assert (path/'predictions.csv').is_file()
    evidence='software test' if str(study) in ['61000024','61000060'] else 'eligibility requires external review'
    
    record=[]; detail=[]; guide=[]
    for ep,a in sc.query('role=="full"').groupby('endpoint'):
        def loss(k):
            t=a[a.model==k].set_index('assignment').sort_index()
            assert list(t.index)==list(range(1,len(t)+1)) and len(t)>=12
            return t[['brier','mae']].values
        v=loss('VoomPlus')
        ds=[]
        for c in ['MainCal','Main','QLPlus']:
            g=loss(c)-v
            ds.append(g)
            assert np.isfinite(g).all()
            detail.append(dict(study=study,endpoint=ep,control=c,B=g[:12,0].mean(),A=g[:12,1].mean(),both=sum(g[:12].min(1)>1e-10)))
        z=np.stack(ds,axis=1)
        win=(z>1e-10).all((1,2)); ok=bool((z[:12].mean(0)>1e-10).all())
        record.append(dict(study=study,endpoint=ep,design=meta["design"],status=evidence,avg=int(ok) if full else "NA",wins=int(win[:12].sum()),first=int(win[0]),extra=len(z)-12,extra_wins=sum(win[12:]),stable=int(ok and win[:12].sum()>=9 and win[0] and win[12:].all()) if full else "NA"))
        for (rule,l),g in dc[(dc.endpoint==ep)&(dc.assignment<=12)].groupby(['rule','loss']):
            assert len(g)==12
            guide.append(dict(study=study,endpoint=ep,rule=rule,loss=l,extra=g.extra.mean(),value=g.value.mean(),voom_minus_rule=v[:12,int(l=='mae')].mean()-g.value.mean()))
    for name,t in [('comparison',detail),('criterion',record),('guide',guide),('stability',sw.query('assignment<=12').groupby(['study','endpoint','alt','ref'],as_index=False)[['change_B','change_A']].sum())]:
        out.mkdir(exist_ok=True,parents=True)
        pd.DataFrame(t).to_csv(out/(str(study)+'_'+name+'.csv'),index=False,lineterminator='\n',float_format='%.12g')
if __name__=='__main__':summarise(*sys.argv[1:])
