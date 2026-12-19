from meta import *
from riskdesign47 import write
from markers43 import markerindex
studies={'154200':(186,16),'190923':(152,16),'201284':(122,8)}
def matrix(e):
 a=meta(e)
 files=sorted(Path('geo').glob('GSE'+e+'*count*.gz'))+sorted(Path('geo').glob('GSE'+e+'*Counts*.gz'))
 files=sorted(set(files))
 read=lambda f:pd.read_csv(f,sep='\t',index_col=0,keep_default_na=False)
 if e=='154200':
  idkey,cond,high,low,group='patient id','src','lesional skin','non-lesional skin','diagnosis'
  c=read(files[0]);genes=c.index.to_numpy()
  assert a.groupby(idkey).gender.nunique().max()==1
 elif e=='190923':
  idkey,cond,high,low,group='participant_id','visit','month1','baseline','arm_type'
  tables=[read(p) for p in files]
  assert all(v.index.equals(tables[0].index) and v.GeneSymbol.equals(tables[0].GeneSymbol) for v in tables)
  for v,w in zip(tables,['DMPA_IM','Copper_IUD','LNG_Implant']):
   assert set(a.title[a.arm_type==w])==set(v.columns[1:])
  genes=tables[0].GeneSymbol.to_numpy();c=pd.concat([v.iloc[:,1:] for v in tables],axis=1)
 else:
  idkey,cond,high,low,group='patient id','sample type','TUMOR','BENIGN','race'
  c=read(files[0]);genes=c.index.to_numpy()
  a.title=a.title.str.split(', ').str[1]
 print(e,c.shape,c.values.dtype,len(set(c)^set(a.title)),c.index.is_unique,flush=True)
 assert c.columns.is_unique and set(a.title)<=set(c) and len(set(c)-set(a.title))==(188 if e=='154200' else 0) and a.title.is_unique and a.gsm.is_unique
 assert a.groupby(idkey)[group].nunique().max()==1
 z=pd.crosstab(a[idkey],a[cond]);ids=sorted(z.index[(z[high]==1)&(z[low]==1)])
 fields=[idkey,'title','gsm',group]
 first,second=[a[a[cond]==s][fields].set_index(idkey).loc[ids] for s in (high,low)]
 pairs=pd.DataFrame(dict(case=first.gsm,control=second.gsm,stratum=first[group]))
 assert len(ids)==studies[e][0] and pairs.index.is_unique
 y=c[list(first.title)+list(second.title)].to_numpy()
 assert y.min()>=0 and np.isfinite(y).all() and y.sum(0).min()>0
 if e!='201284':assert np.all(y==np.rint(y))
 _,sel=markerindex(genes)
 return y,pairs,sel
def prepare(e):
 y,a,sel=matrix(e)
 n,J=studies[e];m=(n-12)//12
 rng=np.random.default_rng([48,int(e)])
 v=rng.permutation(n);D=v[:12];S=np.stack([rng.permutation(v[12:]) for _ in range(J)])
 assert all(np.array_equal(np.sort(np.r_[D,row]),np.arange(n)) for row in S)
 b=S[:,:12*m].reshape(-1,12);inputs=[D]+[np.r_[D,s[:6]] for s in b]
 write(e,np.zeros((1,2*n),int) if e=='201284' else y,inputs+list(b),len(inputs),sel)
 if e=='201284':
  p=Path('ext/'+e);y.astype('float64').T.copy().tofile(p.with_suffix('.bin'))
  np.savetxt(p.with_suffix('.ix'),np.arange(1,len(y)+1),fmt='%d')
  p.with_suffix('.cfg').write_text(f'{e} {len(inputs)} {n} {len(y)} {len(y)} {2*len(inputs)-1}\n')
 np.savez('layout'+e+'.npz',D=D,A=b.reshape(J,m,12),unused=S[:,12*m:],stratum=a.stratum.to_numpy(str) if e!='201284' else np.full(n,'PCBN'))
 a.drop(columns='stratum').to_csv('pairs'+e+'.csv',index=False)
 print(e,m,len(inputs),len(sel),a.stratum.value_counts().to_dict(),flush=True)
if __name__=='__main__':
 for e in sys.argv[1:] or studies:prepare(e)

