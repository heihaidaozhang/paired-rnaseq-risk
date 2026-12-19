from pathlib import Path
import pandas as pd,numpy as np
from functools import lru_cache
ref='RPLP0 RPL13A RPS18 PPIA TBP HPRT1 GUSB YWHAZ'.split()
groups={
 'immune':'PTPRC CD3D CD3E CD79A LST1 TYROBP',
 'vascular':'PECAM1 VWF EMCN KDR RAMP2 CDH5',
 'matrix':'COL1A1 COL1A2 COL3A1 DCN LUM FAP',
 'epithelial':'EPCAM KRT8 KRT18 KRT19 KRT7 MUC1',
 'division':'MKI67 TOP2A BIRC5 UBE2C CDC20 CCNB1',
 'hypoxia':'CA9 SLC2A1 LDHA VEGFA BNIP3 PDK1',
 'erythroid':'HBA1 HBA2 HBB ALAS2 GYPA AHSP',
 'interferon':'ISG15 IFIT1 IFIT3 MX1 OAS1 STAT1'}
genes=' '.join(groups.values()).split()
@lru_cache(None)
def info():
 d=pd.read_csv('geo/gene.gz',sep='\t',dtype=str,quoting=3,keep_default_na=False)
 d['ens']=d.dbXrefs.str.extract('Ensembl:(ENSG[0-9]+)',expand=False)
 return d
def symbols(ids,typ):
 if typ=='symbol':return np.array(ids)
 s=pd.Series(ids,dtype=str).str.split('.').str[0]
 return s.map(info().drop_duplicates(typ,keep=False).set_index(typ).Symbol).fillna('').values
def randomgenes():
 return Path('random43.txt').read_text().split()
def markerindex(names):
 names=np.array(names);ix={g:np.where(names==g)[0] for g in ref+genes+randomgenes()}
 sel=sorted(set(i for s in ix.values() for i in s))
 return ix,sel
def panels(C,names):
 ix,sel=markerindex(names)
 def log(g):return np.log2(.5+C[ix[g]].astype(float).sum(0)) if len(ix[g]) else np.full(C.shape[1],np.nan)
 num=lambda gs:np.isfinite(np.array([log(g)[0] for g in gs])).sum()
 assert num(ref)>=4
 refs=np.nanmedian(np.array([log(g) for g in ref]),axis=0)
 out=[]
 for gs in [genes,randomgenes()]:
  sets=[gs[i:i+6] for i in range(0,len(gs),6)]
  ns=[num(x) for x in sets]
  assert min(ns)>=2,ns
  A=np.column_stack([np.nanmean([log(g) for g in x],axis=0)-refs for x in sets])
  n=len(A)//2
  out.append((A[:n]-A[n:],A[:n],ns))
 return out,sel
if __name__=='__main__':
 # Fixed random protein-coding control from historical breast expression, never the future patients.
 p=next(Path('..').glob('Panel*V41'))
 d=pd.read_csv(p/'geo/BRCApair.gz',sep='\t',index_col=0)
 a=symbols(d.index,'ens')
 z=set(info().loc[info()['type_of_gene']=='protein-coding','Symbol'])
 r=sorted(set(a[(d.to_numpy()>=5).mean(1)>.90])&z-set(genes+ref))
 Path('random43.txt').write_text(' '.join(np.random.default_rng(43).choice(r,48,replace=False)))
 for e in ['343732','268175','337928']:
  names=pd.read_csv('symbols'+e+'.csv',keep_default_na=False).symbol.to_numpy()
  x,s=panels(np.zeros((len(names),2)),names)
  Path('exclude'+e+'.txt').write_text(' '.join(str(i+1) for i in s))
  print(e,len(s),x[0][2],x[1][2])
