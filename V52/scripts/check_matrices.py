"""Recreate pair lists from titles, then check every retained count against raw files.
No import from the fitting, preparation or mapping pipelines.
"""
import gzip,zipfile,tarfile,collections,csv,sys,re
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
def titles(e):
 records=Path(('geo' if e=='154200' else 'metadata')+'/I'+e+'.txt').read_text(encoding='utf8',errors='replace').split('^SAMPLE = ')[1:]
 members=collections.defaultdict(lambda:[[],[]]);libraries={}
 def take(k,status,v):members[k][status].append(v)
 for record in records:
    gsm=record.splitlines()[0]
    line=lambda name:re.search('^!Sample_'+name+' = (.*)',record,flags=re.M)[1]
    a=line('title')
    def att(key):
        return re.search('^!Sample_characteristics_ch1 = '+re.escape(key)+': (.*)',record,flags=re.M)[1]
    if e=='154200':
        arm=line('source_name_ch1')
        if arm in ('lesional skin','non-lesional skin'):take(att('patient id'),int(arm.startswith('non-')),a)
    if e=='137430':
        if a.endswith(('_BL_LS','_BL_NL')):take(att('ptid'),int(a.endswith('_NL')),gsm)
    if e=='141571':
        if att('timepoint')=='Baseline':
            state=att('tissue disease state')
            assert state in ('Les','Non-Les')
            take(att('ptid'),int(state.startswith('Non')),gsm)
    if e=='65832':
        arm=line('source_name_ch1').startswith('non-')
        assert '_LS_' in a or '_NL_' in a
        if arm==('_NL_' in a):take(a.partition('_')[0],int(arm),gsm)
    if e=='177040':
        if re.fullmatch(r'Sp\d+_K_(3|6)h',a):take(a.split('_')[0],int(a.endswith('3h')),a)
    if e=='137143':
        if '-CD14' not in a:
            q=a.split(', ',1)[1].rsplit('-CD',1)
            assert q[1][0] in '48'
            take(q[0],int(q[1][0]=='4'),gsm)
    if e=='193677':
        m=re.search(r'\b(Ileum|Rectum)\b',a,re.I)
        if m:take(a.split('_')[2],int(m[0].lower()=='rectum'),gsm)
    if e=='141221':
        q=a.split('_')[0].rstrip('b')
        if q.endswith(('-1','-2')):take(q[:-2],int(q[-1]=='1'),q.replace('-','_'))
    if e=='116006':
        if a.endswith('_early_withdrawal'):continue
        p,w=a.split('_week')
        if w in ('0','12'):take(p,int(w=='0'),gsm)
    if e=='244679':
        key=a.partition('[')[2][:-2]
        assert ('Adjacent' in a)==(a[-2]=='N')
        take(key,int('Adjacent' in a),gsm)
        libraries[gsm]=line('supplementary_file_1').split('/')[-1]
    if e=='283313':
        if a.split()[2]=='W0':take(a.split()[1],int(' NL ' in a),line('description').split(': ')[-1])
    if e=='306437':
        key,status=a.split('V',1)
        if not status.startswith('12'):take(key,int('PL' in status),line('description').split(': ')[-1])
 return [(a[0],b[0]) for k,(a,b) in sorted(members.items()) if len(a)==len(b)==1],libraries
def rowsxml():
 z=zipfile.ZipFile('raw/GSE283313_Rawcounts.xlsx')
 tags='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
 strings=[''.join(e.itertext()) for e in ET.fromstring(z.read('xl/sharedStrings.xml'))]
 n=0
 with z.open('xl/worksheets/sheet1.xml') as f:
    for _,x in ET.iterparse(f):
        if x.tag!=tags+'row':continue
        n+=1
        zrow=[]
        for c in x:
            v=c.findtext(tags+'v')
            if c.get('t')=='s':v=strings[int(v)]
            zrow.append(v)
        assert len(zrow)==89,n
        yield zrow[2:]
        x.clear()
def audit(e):
 cfg=list(map(int,Path('ext/'+e+'.cfg').read_text().split()))
 n,d=cfg[2:4]
 x=np.memmap('ext/'+e+'.bin',mode='r',dtype='<i4',shape=(2*n,d))
 pairs,files=titles(e)
 if e=='244679':
    names=[p[j] for j in (0,1) for p in pairs]
    with tarfile.open('raw/GSE244679_RAW.tar') as f:
        for i,nm in enumerate(names):
            with gzip.GzipFile(fileobj=f.extractfile(files[nm])) as t:
                next(t)
                col=np.fromiter((int(l.split()[-1]) for l in t),dtype='<i4')
            assert np.array_equal(x[i],col),i
    used=pairs
 else:
    if e=='283313':
        stream=rowsxml();head=next(stream)
    else:
        p=next(Path('geo' if e=='154200' else 'raw').glob('GSE'+e+'*gz'))
        f=gzip.open(p,'rt',encoding='utf8')
        rows=csv.reader(f,delimiter=',' if e in ('141221','306437') else '\t')
        head=next(rows)
        if head[0] in ('GeneID','') or (e=='154200' and not head[0].startswith('MUC')):head=head[1:]
        stream=(r[1:] for r in rows)
    index={h:j for j,h in enumerate(head)}
    used=[p for p in pairs if p[0] in index and p[1] in index]
    assert len(used)==n,(e,len(used),n)
    slots=[index[p[j]] for j in (0,1) for p in used]
    assert len(set(slots))==2*n
    for j,row in enumerate(stream):
        assert len(row)==len(head),(e,j)
        assert np.array_equal(x[:,j],np.asarray([row[k] for k in slots],dtype='float64')),(e,j)
    assert j+1==d
    if e!='283313':f.close()
 assert n==len(used)
 ans=dict(study=e,potential=len(pairs),retained=n,libraries=n*2,rows=d,verified_cells=int(x.size),mismatches=0)
 print(ans,flush=True)
 return ans
if __name__=='__main__':
 r=[audit(e) for e in (sys.argv[1:] or ['193677','177040','137143','141221','116006','244679','283313','306437','137430','141571','65832','154200'])]
 if len(r)==12:
    with Path('checks/matrix_comparison.csv').open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=r[0],lineterminator='\n');w.writeheader();w.writerows(r)
