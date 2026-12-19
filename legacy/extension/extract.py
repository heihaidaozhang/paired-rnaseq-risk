"""Create non-identifying forecasts, outcomes and packed indicator summaries from completed fits."""
from outer import *
from external import new
from scipy.special import expit
import pandas as pd
cache=Path('cache');cache.mkdir(exist_ok=True)
def predict(e,x,disc,pilot,panels,draw,role):
    values=[]
    for a in [.01,.05,.10]:
        ix=ids(e,disc,a)
        methods=[('edgeR',0),('voom',3)] if a==.05 else [('edgeR',0)]
        for endpoint,k in methods:
            rec=dict(study=e,role=role,draw=draw+1,alpha=a,endpoint=endpoint,rows=len(ix),m=len(panels))
            if len(ix):
                sg=np.sign(disc[1,ix])
                z=np.array([r[2,ix]*sg for r in pilot])
                assert len(z)==len(panels)
                p=expit(-2.9197880475487454+.7340060990725358*z.clip(-12,12)).mean(axis=1)
                h=np.array([(r[k,ix]<=a)&(sg*r[k+1,ix]>0) for r in panels])
                y=h.mean(axis=1)
                if role=='original' and a==.05:
                    ref=np.load(root/f'blocks{e}.npz')
                    np.testing.assert_allclose(p,ref['P'][draw],atol=1e-13,rtol=0)
                    np.testing.assert_array_equal(y,ref[endpoint][draw])
                for j,(pi,yi) in enumerate(zip(p,y)):
                    rec[f'p{j}']=pi;rec[f'y{j}']=yi
                if a==.05 and k==0 and role!='redraw':
                    x.append(np.packbits(h,axis=1))
            values.append(rec)
    return values
def fixed(e,role):
    loc=root if role=='original' else Path('.')
    if role=='original':shutil.copy2(root/f'exclude{e}.txt','.')
    a=np.load(loc/f'layout{e}.npz')['A']
    J,m,r=a.shape
    disc=fit(e,1,loc)
    x=[];data=[]
    for j in range(J):
        v=[fit(e,2+j*m+i,loc) for i in range(m)]
        w=[fit(e,2+J*m+j*m+i,loc) for i in range(m)]
        data.extend(predict(e,x,disc,v,w,j,role))
    ix=ids(e,disc,.05)
    np.savez_compressed(cache/f'indicators{e}.npz',lab=np.array(x),ix=ix,sg=np.sign(disc[1,ix]))
    return data
def redraw(e):
    z=np.load(f'redraw{e}.npz')
    I=np.load(f'pilot{e}.npy')
    data=[]
    for j in range(30):
        disc=fit(e,j+1)
        a=[fit(e,i) for i in I[j] if i>0]
        b=[fit(e,i,root) for i in z['source'][j]]
        data.extend(predict(e,[],disc,a,b,j,'redraw'))
    return data
if __name__=='__main__':
    for task in sys.argv[1:] or ['original','redraw','external','join']:
        if task=='join':
            df=pd.concat([pd.read_csv(cache/f'{r}.csv',float_precision='round_trip') for r in ['original','redraw','external']],ignore_index=True)
            df.to_csv(cache/'blocks.csv',index=False)
            print('total',len(df))
        else:
            records=[]
            for e in (new if task=='external' else series):
                records.extend(redraw(e) if task=='redraw' else fixed(e,task))
            pd.DataFrame(records).to_csv(cache/f'{task}.csv',index=False)
            print(task,len(records))

