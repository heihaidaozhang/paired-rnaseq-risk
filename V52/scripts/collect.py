"""Extract non-person-level inputs for the offline audit, after fitting only.
Construct events from raw test arrays a second time. Only aggregate quantities leave this step.
"""
from pathlib import Path as P
import numpy as np,pandas as pd,sys
from pairing import cohorts,targets
root=P('replay')
def assay(e,key,what):
 path=P('fit')/(key+e+'_'+what+('_both.bin' if key=='main' else '_q.bin'))
 assert path.with_suffix('.ok').exists()
 a=np.fromfile(path,dtype='<f8').reshape(6 if key=='main' else 3,-1)
 assert np.isfinite(a).all()
 return a
def targets2():
 h=np.load('source/frozen_predictions.npz')
 df=pd.DataFrame(np.column_stack([h['p'].T,h['y'].T]),columns=[t+str(i+1) for t in ('p','s') for i in range(14)])
 df.iloc[:,14:]=df.iloc[:,14:].astype(int)
 df.to_csv(root/'origin.tsv.gz',sep='\t',float_format='%.17g',index=False,lineterminator='\n',compression={'method':'gzip','mtime':0})
 for e,v,pan in [(targets[0],'',2),(targets[1],'',1),('306437','M',2),('306437','P',1),('306437','A',1)]:
    f=np.load(f'work/map{e}.npz');si=f['si'];ti=f['ti']
    assert all(h['symbol'][si]==np.load(f'work/symbol{e}.npy')[ti])
    edges={'row':si+1}
    for j in range(24):
        for k in range(pan):
            t=assay(e,'bridge',f'{v}{j}Y{k}')
            event=(np.sign(t[1,ti])==h['sg'][si])&(t[0,ti]<=1/20)
            edges[f'y{j+1}_{k+1}']=event.astype('uint8')
    pd.DataFrame(edges).to_csv(root/f'target{e}{v}.tsv.gz',sep='\t',index=False,lineterminator='\n',compression={'method':'gzip','mtime':0})
    print('target',e,v,len(si),len(edges)-1)
def forecasts(e):
 d=assay(e,'main','0D')
 m=(d[0]<=1/20)&(d[1]!=0)
 m[np.loadtxt(f'exclude{e}.txt',dtype=int)-1]=False
 sign=np.sign(d[1,m]);p=[];y=[]
 for j in range(8):
    Q=[];T=[]
    for k in range(8):
        t=assay(e,'main',f'{j}Y{k}')
        T.append((t[0,m]<=1/20)&(np.sign(t[1,m])==sign))
        a=assay(e,'main',f'{j}P{k}')
        z=a[[2,5]][:,m]*sign
        Q.append(1/(1+np.exp(2.9197880475487454-.7340060990725358*np.maximum(-12,np.minimum(12,z)))))
    p.append(Q);y.append(T)
 np.savez_compressed(root/f'forecasts{e}.npz',p=np.transpose(p,(0,2,1,3)),y=np.asarray(y,dtype='uint8'))
 print(e,'forecast rows',len(sign))
def blocks(e,stage):
 v=pd.read_csv(f'results/{stage}{e}.csv',float_precision='round_trip')
 keys=['study','stage','draw']+['alpha','beta','rows']+[f'{a}{k}' for a in 'py' for k in range(8)]
 av=v.reindex(columns=keys)
 assert ((av.rows==0)==(av.p0.isna())).all()
 av.to_csv(root/f'{stage}{e}.csv',index=False,lineterminator='\n',float_format='%.17g')
def run(s):
 root.mkdir(exist_ok=True)
 if s=='target':targets2()
 else:
    for e in cohorts:
        if s=='main':forecasts(e)
        blocks(e,s)
if __name__=='__main__':
 for s in (sys.argv[1:] or ['target','main','redraw','influ']):run(s)
