from pathlib import Path
import numpy as np,pandas as pd,re
from markers43 import markerindex,symbols
def write(e,x,sets,n_input,exclude):
 assert np.min(x)>=0 and np.all(x==np.round(x)) and np.max(x)<2**31
 root=Path('ext');root.mkdir(exist_ok=True)
 p=root/e;d,n=x.shape
 x.astype(np.int32).T.copy().tofile(p.with_suffix('.bin'))
 np.savetxt(p.with_suffix('.ix'),np.arange(1,d+1),fmt='%d')
 p.with_suffix('.sets').write_text(''.join(' '.join(str(i+1) for i in sorted(a))+'\n' for a in sets))
 p.with_suffix('.cfg').write_text(f'{e} {n_input} {n//2} {d} {d} {len(sets)}\n')
 np.savetxt('exclude'+e+'.txt',np.array(exclude)+1,fmt='%d')
def order(e,n):
 rng=np.random.default_rng([47,int(e)])
 v=rng.permutation(n);m=(n-12)//12
 return v[:12],np.stack([rng.permutation(v[12:])[:12*m].reshape(m,12) for j in range(48)])
def prep():
 e='275647';C=pd.read_csv('geo/'+e+'.gz',index_col=0)
 meta={}
 for t in Path('geo/I275647.txt').read_text(encoding='utf8').split('^SAMPLE = ')[1:]:
  a=re.search('!Sample_title = (.+)',t)[1]
  z=dict(re.findall('Sample_characteristics_ch1 = (.+?): (.+)',t))
  assert {'C':'Tumor','N':'Normal'}[a[0]]==z['genotype'] and a not in meta
  meta[a]=(z['age'],z['Sex'])
 assert set(C)==set(meta) and len(meta)==216
 ids=sorted(x[1:] for x in C if x[0]=='C')
 assert all(meta['C'+i]==meta['N'+i] for i in ids)
 b=[h+i for h in 'CN' for i in ids]
 assert len(ids)==108 and C.index.is_unique
 z=C[b];names=symbols(z.index,'ens');_,sel=markerindex(names)
 # retain submitted features and all duplicated versions, exclude all mapped controls
 D,S=order(e,len(ids));p=S.reshape(-1,12)
 inp=[D]+[np.r_[D,a[:6]] for a in p]
 assert all(len(set(D)|set(v.ravel()))==108 for v in S)
 write(e,z.values,inp+list(p),len(inp),sel)
 print('PASS',e,z.shape,len(sel),len(inp),len(p))
if __name__=='__main__':prep()
