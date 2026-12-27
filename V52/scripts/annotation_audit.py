"""Optional read-only audit of identifier-to-symbol correspondence.
No model fitting. Original row labels and one-to-one joins stay unchanged.
Point this program to a compressed NCBI human gene_info table. From a clean
workflow extraction it also needs the 36 inputs or the associated cache.
"""
from pathlib import Path as P
from collections import Counter
from argparse import ArgumentParser
import gzip,zipfile,csv,sys,re,hashlib,tarfile
import xml.etree.ElementTree as ET
import numpy as np
SCREENS=['154200','177040','137143','193677','141221','116006','244679','283313','306437','137430','141571','65832']
TARGETS=set(SCREENS[6:])
KEY_ENSEMBL={'177040','141221','244679','283313'}
def hashof(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1<<20),b''):h.update(b)
    return h.hexdigest()
def vector_hash(names):
    assert not any('\n' in s or '\r' in s for s in names)
    return hashlib.sha256(('\n'.join(names)+'\n').encode()).hexdigest()
def database(gene):
    official=set();geneid={};ens={};latest='0';taxa=Counter()
    def register(key,symbol,book):
        if key:book[key]='' if key in book else symbol
    with gzip.open(gene,'rt',encoding='utf8') as f:
        fields=next(f).rstrip('\r\n').split('\t')
        assert fields[1:3]==['GeneID','Symbol'] and fields[5]=='dbXrefs' and fields[14]=='Modification_date'
        for line in f:
            fields=line.rstrip('\r\n').split('\t')
            assert fields[0].isdigit()
            taxa[fields[0]]+=1
            latest=max(latest,fields[14])
            s=fields[2];official.add(s)
            register(fields[1],s,geneid)
            found=re.search(r'Ensembl:(ENSG\d+)',fields[5])
            if found:register(found[1],s,ens)
    # Match the entire supplied file, as in the frozen V51 markers routine.
    # The provider's Homo_sapiens table also includes a few entries with other taxonomy labels.
    assert taxa['9606']>100000 and taxa['9606']>.99*sum(taxa.values())
    print('Supplied NCBI table',dict(taxa),flush=True)
    return official,geneid,ens,latest
def workbook(p):
    ns='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
    with zipfile.ZipFile(p) as z:
        shared=[''.join(x.itertext()) for x in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        with z.open('xl/worksheets/sheet1.xml') as f:
            for event,row in ET.iterparse(f):
                if row.tag!=ns+'row':continue
                c=row[0];assert c.get('r','').startswith('A')
                a=c.findtext(ns+'v')
                if c.get('t')=='s':a=shared[int(a)]
                if int(row.get('r'))==1:assert a=='GeneID'
                else:yield a
                row.clear()
def primary_keys(p,e):
    override=[]
    if e=='283313':
        return list(workbook(p)),override
    if e=='244679':
        # The count preparation checks the first three fields in all 48 files for equality.
        with tarfile.open(p,mode='r:') as t:
            members=t.getmembers()
            assert len(members)==48 and all(k.isfile() for k in members)
            with gzip.GzipFile(fileobj=t.extractfile(members[0])) as f:
                next(f)
                a=[l.decode('utf8').split()[:2] for l in f]
            return [b[0] for b in a],[b[1] for b in a]
    sep=',' if e in ('141221','306437') else '\t'
    with gzip.open(p,'rt',encoding='utf8',newline='') as g:
        rows=csv.reader(g,delimiter=sep)
        next(rows)
        return [r[0] for r in rows],override
def source_list(current):
    if current:return np.loadtxt('payload/source_list.tsv',skiprows=1,dtype='int64')[:,0]-1
    return np.load('source/frozen_predictions.npz',allow_pickle=False)['ix']
def rowlabels(e,current,cache):
    if current:
        with np.load('payload/labels.npz',allow_pickle=False) as arr:return arr[e].tolist()
    if e=='154200':
        with gzip.open(cache/'geo/GSE154200_countMat.txt.gz','rt',encoding='utf8') as f:
            next(f);rows=[r[0] for r in csv.reader(f,delimiter='\t')]
        return rows
    return np.load('work/symbol'+e+'.npy',allow_pickle=False).tolist()
def calculate(gene,cache):
    group,gid,ens,latest=database(gene)
    refhash=hashof(gene)
    seals=[l.split('  ')[0] for p in P('plan').glob('*.sha256') for l in p.read_text(encoding='utf8').splitlines() if l.endswith('  geo/gene.gz')]
    assert len(set(seals))==1
    old=seals[0]==refhash
    src=source_list(P('payload/labels.npz').is_file())
    current=P('payload/labels.npz').is_file()
    names=rowlabels('154200',current,cache)
    chosen=set(names[i] for i in src)
    occ=Counter(names)
    prior=set()
    roots=P('frozen/v51')
    sys.path.insert(0,str(roots.resolve()))
    from markers43 import genes,ref
    prior.update(genes+ref+(roots/'random43.txt').read_text().split())
    assert len(prior)==104 and len(src)==5141
    # The separate historical transfer source was tracked in the public input manifest.
    sealed={'geo/GSE154200_countMat.txt.gz':'265f511f19df250757de1f54af4830a0498c7954311c55b043a474a0793df0ce'}
    for p in P('plan').glob('*.sha256'):
        for l in p.read_text(encoding='utf8').splitlines():
            h,k=l.split('  ',1)
            if k.startswith('raw/GSE') or k.startswith('geo/GSE154200_countMat'):sealed[k]=h
    rows=[]
    for e in SCREENS:
        files=[k for k in sealed if k.startswith('raw/GSE'+e) or (e=='154200' and k.startswith('geo/GSE154200_countMat'))]
        assert len(files)==1,(e,files)
        f=cache/files[0]
        assert hashof(f)==sealed[files[0]]
        first,custom=primary_keys(f,e)
        book=ens if e in KEY_ENSEMBL else gid
        x=[book.get(k.partition('.')[0],'') for k in first] if e!='154200' else first
        if custom:
            x=[s if s in group or s in chosen else v for s,v in zip(custom,x)]
        archived=rowlabels(e,current,cache)
        assert len(archived)==len(first)==len(x)==int(P('ext/'+e+'.cfg').read_text().split()[3])
        changed=sum(u!=v for u,v in zip(x,archived))
        mask={k for k,x1 in enumerate(x,1) if x1 in prior}
        fixed=set(int(n) for n in P('exclude'+e+'.txt').read_text().split())
        orig=matched=lost=gained=None
        if e in TARGETS:
            c=Counter(x);rev={g:i for i,g in enumerate(x) if c[g]==1 and g}
            joined={(j,rev[names[i]]) for j,i in enumerate(src) if occ[names[i]]==1 and names[i] in rev}
            with np.load('work/map'+e+'.npz',allow_pickle=False) as d:
                before=set(zip(d['si'].tolist(),d['ti'].tolist()))
            orig=len(before);matched=len(joined);lost=len(before-joined);gained=len(joined-before)
        if old:
            assert changed==len(mask^fixed)==0 and not lost and not gained,e
        rows.append(dict(study=e,referenceSHA256=refhash,frozenReference=old,newestRowDate=latest,
             nativeRows=len(x),changedNames=changed,maskChanges=len(mask^fixed),frozenLinks=orig,
             computedLinks=matched,missingLinks=lost,additionalLinks=gained,computedLabelSHA256=vector_hash(x),
             frozenLabelSHA256=vector_hash(archived)))
        print('annotation',e,len(x),changed,len(mask^fixed),lost,gained,flush=True)
    return rows
if __name__=='__main__':
    p=ArgumentParser(description=__doc__)
    p.add_argument('gene_info',type=P)
    p.add_argument('--input-cache',type=P,default=P('.'))
    p.add_argument('--output',type=P,default=P('checks/annotation_check.csv'))
    a=p.parse_args()
    if not __debug__:raise SystemExit('Enable assertions')
    rows=calculate(a.gene_info,a.input_cache)
    a.output.parent.mkdir(exist_ok=True,parents=True)
    with a.output.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader();w.writerows(rows)
    print('Checked input version',rows[0]['referenceSHA256'],'latest date',rows[0]['newestRowDate'])
    print('Changed names',sum(d['changedNames'] for d in rows),'masks',sum(d['maskChanges'] for d in rows))