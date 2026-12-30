"""Post hoc sensitivity. Run in V57 root after reproduce.py full. No refitting."""
from pathlib import Path as P
import os
for key in ('V54','V55','V56'):
    if (P('upstream')/key).is_dir():os.environ[key]=str((P('upstream')/key).resolve())
from design import studies,predict,m,coefs,ps,np,pd,save
from external import aux,forecast
from scipy.special import expit,logit
def main():
    out=[]
    for e in studies+list(aux):
        old=e in studies
        x,rows,f,_=(predict if old else forecast)(e)
        root=P('private' if old else 'private/new')
        result=pd.read_csv(P('results' if old else 'additional')/'contrasts.csv')
        ref=result.query('method=="Main" and endpoint=="QL" and study=='+e).set_index('assignment')
        coef=coefs[1]['Main'][3]
        assert abs(coef-1.76087152393)<1e-10
        sign=1 if e in ps else -1
        saved=x['features'][:,0].copy()
        assert np.all(2*saved-1==sign)
        x['features'][:,0]=.5
        neutral=m.predict(x,*coefs)['Main'][:12]
        x['features'][:,0]=saved
        for j in range(12):
            z=np.fromfile(root/f'{e}_{j+1}.bin').reshape(3,8,-1)[:,:,x['ti']]
            Y=(z[:,3]<=.05)&(z[:,2]*m.F['sg'][x['si']]>0)
            p=f['Gene'][j];q=f['Main'][j];q0=neutral[j]
            assert np.allclose(expit(logit(q)-coef*sign),q0,rtol=0,atol=1e-12)
            def losses(w):
                b=np.array([np.mean((w-y)**2) for y in Y]);a=np.abs(w.mean(1)-Y.mean(1)[:,None]).mean(1)
                return np.array([b[:2].mean(),a[:2].mean(),b[2],a[2]])
            base=losses(p)
            assert np.max(np.abs(losses(q)-base-ref.loc[j+1,['db6','da6','db12','da12']].astype(float).values))<1e-10
            for k,a in [('original',q),('neutral',q0)]:
                b6,a6,b12,a12=losses(a)-base
                gap=(a-p).mean()
                out.append(dict(study=e,assignment=j+1,model=k,gap=gap,db6=b6,da6=a6,db12=b12,da12=a12,
                    forward=int(min(b6,a6)>1e-10 and max(b12,a12)<-1e-10),
                    opposite=int(max(b6,a6)<-1e-10 and min(b12,a12)>1e-10),
                    higher_gains=int(gap*(b12-b6)<-1e-10)))
    save(out,'diagnosis57.csv')
    t=pd.DataFrame(out)
    print(t.groupby(['study','model'])['gap'].mean().unstack().round(4))
    for u in [t[t.assignment==1],t]:
        print(u.groupby('model')[['forward','opposite','higher_gains']].sum())
    print('sign changes',int((t.query('model=="original"').gap.values*t.query('model=="neutral"').gap.values<0).sum()))
if __name__=='__main__':main()
