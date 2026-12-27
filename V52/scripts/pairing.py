"""V52 outcome-free recruitment rules. No outcome file or fit read by this module."""
from pathlib import Path as P
import numpy as np,pandas as pd
import sys,re,csv,gzip,json
from inventory import ids
from describe import read
from retrieve import source
cohorts=['177040','137143','193677','141221','116006']
targets=['244679','283313']
series=cohorts+targets
desc=dict(zip(series,['Unstimulated monocytes, 6 h vs 3 h','CD8 vs CD4 T cells','Ileum vs rectum','Adipose, CID2 vs CID1','Whole blood, week 12 vs baseline','Psoriasis, lesional vs adjacent normal','Psoriasis, baseline lesional vs nonlesional']))
filekeys=dict(zip(series,['177040:0','137143:N','193677:N','141221','116006:N','244679','283313']))
def counts_path(e):
 return P('raw')/source(filekeys[e])[0]
def delim(e):return {'141221':',','193677':'\t'}.get(e,'\t')
def header(e,partial=False):
 p=counts_path(e)
 if partial and not p.exists():p=p.with_suffix(p.suffix+'.partial')
 with gzip.open(p,'rt',encoding='utf8') as g:
    h=next(csv.reader(g,delimiter=delim(e)))
    if h[0]=='GeneID':h=h[1:]
 assert len(h)==len(set(h))
 return h
def pairs(e,partial=False):
 e=str(e);a=read(e);N=len(a);a['col']=a.title;v=[];case='1';ctl='0'
 if e=='177040':
    a=a.loc[a.stimulation=='Control'].copy()
    a['key']=a.title.str.extract('^(Sp[0-9]+)_K_');a['arm']=a['time point']
    assert (a.arm==a.title.str.split('_').str[-1]).all()
    case,ctl='6h','3h';v=['Sex']
 elif e=='137143':
    a['key']=a.title.str.extract(', (.+)-CD')
    a['arm']=a['cell type'];a['col']=a.gsm
    case,ctl='CD8+ T cells','CD4+ T cells';v=['disease state','gender','age at exam']
    assert a.arm.equals(a.source)
 elif e=='193677':
    a['key']=a.title.str.extract('^MSCCR_reGRID_([0-9]+)_Biopsy_');a['arm']=a.regionre
    a['col']=a.gsm
    case,ctl='Ileum','Rectum';v=['demographics_gender','study_eligibility_age_at_endo','ibd_disease']
 elif e=='141221':
    a['key']=a.individual;a['arm']=a.iloc[:,0].str[-4:]
    a['col']=a.title.str.split('_S').str[0].str.replace('-','_',regex=False).str.replace('b$','',regex=True)
    assert (a.col.str.rsplit('_',n=1).str[0]==a.key.str.replace('-','_',regex=False)).all()
    assert (a.col.str[-1]==a.arm.str[-1]).all()
    case,ctl='CID2','CID1'
 elif e=='116006':
    a['key']=a.title.str.extract('^(subjectSLE[0-9]+)_');a['arm']=a.timepoint;a['col']=a.gsm
    case,ctl='12','0';v=['drug dose','subject sex','subject age','recruitment site']
    assert a[a.arm.isin([case,ctl])].apply(lambda r:r.title.endswith('_week'+r.arm),axis=1).all()
 elif e=='244679':
    a['key']=a.title.str.extract(r'\[(\d+)[ND]\]$');a['arm']=a.tissue;a['col']=a.gsm
    case,ctl='Lesional Psoriatic skin','Adjacent normal skin';v=['age of onset']
    assert (a.title.str.endswith('D]')==(a.arm==case)).all()
 elif e=='283313':
    a=a[a.title.str.contains(' W0 ')].copy();a['key']=a.title.str.extract('^Pt ([0-9]+) W0 ')
    a['arm']=a.title.str.split().str[3];a['group']=a.title.str.split().str[4];case,ctl='L','NL';v=['group']
    a['col']=a.gsm
 else:raise ValueError(e)
 assert a.key.notna().all() and a.arm.notna().all()
 b=pd.crosstab(a.key,a.arm)
 i=sorted(b[(b[case]==1)&(b[ctl]==1)].index)
 complete=len(i)
 first,last=[a[a.arm==g].set_index('key').loc[i] for g in [case,ctl]]
 for c in v:assert first[c].equals(last[c]),(e,c)
 if e in cohorts:
    cols=set(header(e,partial))
    i=[s for s in i if first.at[s,'col'] in cols and last.at[s,'col'] in cols]
    assert len(i)>=108,(e,len(i))
 else:assert len(i)>=12
 df=pd.DataFrame({f'{k}_{t}':r.loc[i,k] for t,r in [('A',first),('B',last)] for k in ['gsm','col']},index=i)
 assert len(set(df.gsm_A)|set(df.gsm_B))==len(set(df.col_A)|set(df.col_B))==len(df)*2
 return df,dict(study=e,contrast=desc[e],libraries=N,complete=complete,eligible=len(i),missing_count=complete-len(i))
def audit(partial=False):
 previous=set(P('screen/historicalIDs.txt').read_text().split());mentioned=json.loads(P('screen/mentioned.json').read_text());used=json.loads(P('screen/prior.json').read_text());trace=[];seen=set()
 for e in series:
    assert e not in used
    df,row=pairs(e,partial)
    s=P(f'metadata/S{e}.txt').read_text(encoding='utf8',errors='replace')
    x=P(f'metadata/I{e}.txt').read_text(encoding='utf8',errors='replace')
    assert set(re.findall('!Series_sample_id = (GSM[0-9]+)',s))==set(re.findall(r'\^SAMPLE = (GSM[0-9]+)',x))
    records=ids(s)|ids(x)
    key=re.findall(r'PRJ[A-Z]+[0-9]+',s)[0]
    row.update(project=key,pmid='|'.join(re.findall('Series_pubmed_id = (.*)',s)),catalogue_only=int(e in mentioned),prior_common=len(previous&records),new_common=len(seen&records),bioSamples=sum(t.startswith('SAM') for t in records),experiments=sum(t.startswith('SRX') for t in records))
    if row['prior_common'] or row['new_common']:raise ValueError((e,len(previous&records),len(seen&records)))
    sel=set(df.gsm_A)|set(df.gsm_B)
    for prefix in ['SAMN','SRX']:
        keys=[v for sample in x.split('^SAMPLE = ')[1:] if sample.splitlines()[0] in sel for v in set(re.findall(prefix+r'\d+',sample))]
        assert len(keys)==len(set(keys))==len(sel),(e,prefix,len(keys),len(set(keys)),len(sel))
    seen.update(records);trace.append(row)
    print(e,row)
    if not partial:
        df.to_csv(f'work/pairs{e}.csv',index_label='key',lineterminator='\n')
 if not partial:pd.DataFrame(trace).to_csv('results/cohorts.csv',index=False,lineterminator='\n')
if __name__=='__main__':audit('--headers-only' in sys.argv)
