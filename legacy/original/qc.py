"""Read only completed fits and aggregate block diagnostics, without donor or sample IDs."""
from pathlib import Path
import numpy as np
import pandas as pd

def summarize():
    out=[]
    for e in ('154200','190923','201284','96783'):
        b = np.load('blocks'+e+'.npz')
        ix,sg=b['ix'],b['sg']
        n=b['P'].size
        d=Path('fit/'+e+'_1q.ok').read_text().split()
        for k in range(n):
            j=n+k+2
            code=Path('fit/'+e+'_'+str(j)+'q')
            meta=list(map(int,code.with_suffix('.ok').read_text().split()))
            assert meta[:3]==[int(e),j,12]
            y=np.fromfile(code.with_suffix('.bin')).reshape(6,-1)
            flags=y[0]<=.05
            assert flags.sum()==meta[-1]
            same=flags[ix]&(sg*y[1,ix]>0)
            opposite=flags[ix]&(sg*y[1,ix]<0)
            assert same.mean()==b['edgeR'].flat[k]
            out.append([e,k+1,int(d[3]),int(d[5]),len(ix),meta[3],meta[5],same.sum(),opposite.sum()])
    z=pd.DataFrame(out,columns='study block discoveryTested discoveryBH listRows tested BH same opposite'.split())
    z.to_csv('validation_qc.csv',index=False)
    print(z.groupby('study').apply(lambda d: (len(d),sum(d.same==0),sum(d.BH==0),sum(d.same),sum(d.opposite),d.tested.min(),d.tested.max())))
if __name__=='__main__':
    summarize()

