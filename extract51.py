"""Read R fits. Only aggregate values, no patient identifiers or expression matrices, leave the analysis directory."""
from jobs51 import *
from external51 import new
import pandas as pd,gzip
from markers43 import ref,groups,symbols
from scipy.special import expit
oldset=['154200','201284','96783','181143']
def fits(e,tag,stage,mode='both'):
    p=P(f'fit/{stage}{e}_{tag}_{mode}.bin')
    assert p.with_suffix('.ok').exists(),p
    return np.fromfile(p).reshape(6 if mode=='both' else 3,-1)
def archived(e):
    src=prev if e=='181143' else old
    z=np.load(src/f'layout{e}.npz')
    n=len(z['A'])*len(z['A'][0])
    def get(j):return np.fromfile(src/f'fit/{e}_{j}q.bin').reshape(6,-1)
    return z,get(1),[get(2+i) for i in range(4)],[get(2+n+i) for i in range(4)]
def bio(e):
    src=P('.') if e in new else prev if e=='181143' else old
    cfg=(src/f'ext/{e}.cfg').read_text().split()
    n,d=map(int,cfg[2:4])
    X=np.memmap(src/f'ext/{e}.bin',dtype='float64' if e=='201284' else 'int32',mode='r',shape=(2*n,d))
    loc=next((src/'geo').glob(f'GSE{e}*.gz'))
    with gzip.open(loc,'rt',encoding='utf8') as f:
        next(f);names=np.array([s.split(',' if e=='181143' else '\t')[0].strip('"') for s in f])
    assert len(names)==d
    if e=='96783':names=symbols(names,'ens')
    sel={k:np.flatnonzero(np.isin(names,v if isinstance(v,list) else v.split())) for k,v in {'ref':ref,**{key:groups[key] for key in ['epithelial','immune','matrix','interferon']}}.items()}
    mask=np.loadtxt(f'exclude{e}.txt',int)-1
    for k,v in sel.items():assert len(v)>=2 and set(v)<=set(mask),(e,k,len(v))
    depth=X.sum(1)
    total={k:np.log2(.5+1.e6*X[:,ix]/depth[:,None]).mean(1) for k,ix in sel.items()}
    shifts={k:(a[:n]-a[n:])-(total['ref'][:n]-total['ref'][n:]) for k,a in total.items() if k!='ref'}
    stable=depth/(10**6)
    def calc(i):
        lib=np.log2(stable[np.r_[i,n+i]])
        xy=X[i]/stable[i,None];yx=X[n+i]/stable[n+i,None]
        keep=(np.count_nonzero(xy>=1,0)+np.count_nonzero(yx>=1,0))>=12
        delta=np.log2(xy[:,keep]+.5)-np.log2(yx[:,keep]+.5)
        return dict(depth=lib.mean(),depthSD=lib.std(ddof=1),heterogeneity=np.median(delta.std(0,ddof=1)),**{k:np.mean(v[i]) for k,v in shifts.items()})
    return calc
def forecast(z):return expit(-2.9197880475487454+.7340060990725358*z.clip(-12,12)).mean()
def convert(e,role,j,D,pilots,valid,blocks=None,annot=None,ds=None):
    exclude=np.loadtxt(f'exclude{e}.txt',int)-1
    rec=[];bio_rows=[]
    for a in ([.05] if role=='boot' else [.01,.05,.1]):
        hits=(D[0]<=a)&(D[1]!=0);hits[exclude]=False;ix=np.flatnonzero(hits)
        signs=np.sign(D[1,ix])
        for b in ([.05] if role=='boot' else [.01,.05,.1]):
            v=dict(study=e,role=role,draw=j+1,selection=a,validation=b,rows=len(ix))
            if len(ix):
                for i,(p,t) in enumerate(zip(pilots,valid)):
                    v[f'p{i}']=forecast(p[2,ix]*signs)
                    v[f'y{i}']=np.mean((t[0,ix]<=b)&(t[1,ix]*signs>0))
                    if len(p)==6 and len(t)==6 and role!="boot":
                        v[f'v{i}']=forecast(p[5,ix]*signs)
                        v[f'w{i}']=np.mean((t[3,ix]<=b)&(t[4,ix]*signs>0))
                    if ds is not None:v[f's{i}']=forecast(ds[i][2,ix]*signs)
                    if a==b==.05 and annot is not None:
                        bio_rows.append(dict(study=e,role=role,draw=j+1,block=i+1,**annot(blocks[i]),y=v[f'y{i}'],bhHits=int(np.sum(t[0]<=.05))))
            rec.append(v)
    return rec,bio_rows
def collect(stage,e,num=None):
    annot=None if stage=='boot' else bio(e)
    ds=None
    if stage in ['test','fixed'] and e!='201284':
        ds=[fits(e,'0P'+str(i),'pilot','ds') for i in range(4)]
    if stage=='fixed':
        z,D,p,v=archived(e)
        return convert(e,stage,0,D,p,v,z['A'][0,:4],annot,ds)
    mode='q' if stage=='boot' else 'both'
    if stage=='test':A=np.load('ext/test'+e+'.npz')['A']
    else:A=np.load('ext/'+stage+e+'.npy')
    data=[];B=[]
    for j,x in enumerate(A[:num]):
        D=fits(e,f'{j if stage=="fresh" else 0}D',stage,mode)
        p,v=[[fits(e,f'{j}{tag}{i}',stage,mode) for i in range(4)] for tag in ['P','Y']]
        role='subset65' if e=='93326' and j>=8 else stage
        rows,bio_rows=convert(e,role,j,D,p,v,x[1:] if stage=='fresh' else x,annot,ds if j==0 else None)
        data+=rows;B+=bio_rows
        if stage=='boot':
            rows[0]['distinct']=len(np.unique(x))
            rows[0]['betweenRepeat']=len(set(x[:24])&set(x[24:]))
    return data,B
def pack():
    fixed=pd.read_csv(prev/'cache/blocks.csv').query("alpha==.05 and endpoint=='edgeR' and role!='redraw' and rows>0")
    fixed.to_csv('cache/fixed.csv',index=False)
    roster=pd.read_csv(prev/'cache/blocks.csv').query("alpha==.05 and endpoint=='edgeR' and role=='redraw' and study in (154200,201284)").copy()
    for e in ['154200','201284']:
        D=np.load(old/f'layout{e}.npz')['D']
        A=np.load(f'ext/fresh{e}.npy')[:,0]
        z=np.load(prev/f'redraw{e}.npz')['D']
        roster.loc[roster.study==int(e),'overlap']=np.isin(z,D).sum(1)
    roster[['study','draw','rows','overlap']+list('py'[i]+str(j) for i in range(2) for j in range(4))].to_csv('cache/legacy.csv',index=False)
    r=[];b=[]
    for stage,studies in [('fixed',oldset),('fresh',oldset[:2]),('test',new),('boot',['154200'])]:
        for e in studies:
            a,c=collect(stage,e);r+=a;b+=c
            print(stage,e,len(a),len(c),flush=True)
    f=pd.DataFrame(r)
    for e in ['154200','201284']:
        D=np.load(old/f'layout{e}.npz')['D']
        A=np.load(f'ext/fresh{e}.npy')[:,0]
        f.loc[(f.study==e)&(f.role=='fresh'),'overlap']=np.repeat(np.isin(A,D).sum(1),9)
    f.to_csv('cache/study.csv',index=False)
    pd.DataFrame(b).to_csv('cache/diagnostics.csv',index=False)
if __name__=='__main__':pack()



