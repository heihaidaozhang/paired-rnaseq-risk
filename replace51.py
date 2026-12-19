"""Post hoc replacement diagnostics. New patient at each position, no duplicate within a partition."""
from jobs51 import *
from extract51 import archived,fits,convert
import pandas as pd
def design():
    z,D,p,v=archived('154200')
    A=z['A'][0];disc=z['D']
    # Other 48 mutually distinct, never used in the base analysis of these four blocks.
    assert len(np.unique(np.r_[disc,A[:8].ravel()]))==108
    jobs=[]
    for j in range(48):
        i,k=divmod(j,12)
        x=A[i].copy()
        x[k]=A[4+i,k]
        jobs.append((str(j)+'Y',x))
        if k<6:jobs.append((str(j)+'P',np.r_[disc,x[:6]]))
    write('swap','154200',jobs)
def pack():
    z,D,p,v=archived('154200')
    rows=[]
    for j in range(48):
        i,k=divmod(j,12);Pj=p.copy();Vj=v.copy()
        Vj[i]=fits('154200',str(j)+'Y','swap','q')
        if k<6:Pj[i]=fits('154200',str(j)+'P','swap','q')
        a,_=convert('154200','boot',j,D,Pj,Vj)
        h=a[0]
        rows.append(dict(position=j+1,block=i+1,inPilot=int(k<6),**{f'{l}{b}':h[f'{l}{b}'] for l in 'py' for b in range(4)}))
    pd.DataFrame(rows).to_csv('cache/replacement.csv',index=False)
if __name__=='__main__':
    design()
    run('swap',['154200'],int(sys.argv[1]),'q')
    pack()

