"""Compare unrounded native assay arrays in two local count-level reruns.
No reference information is used to fit or score the evaluated predictor.
Use the predeclared primary 0.05 cutoff. All row counts are occurrences.
"""
import argparse,csv,hashlib,os,sys
from pathlib import Path as P
import numpy as np
SCHEME=[('hist',['154200']),('bridge',['244679','283313','306437','137430','141571','65832']),
        ('main',['177040','137143','193677','141221','116006'])]
def same(a,b,p):
    one=(a/p).read_bytes()
    assert one==(b/p).read_bytes(),p
    return one.decode('utf8')
def raw(path,d,h):
    assert path.stat().st_size==d*h*8 and path.with_suffix('.ok').is_file()
    r=np.fromfile(path,dtype='<f8').reshape(-1,3,d)
    m=path.with_suffix('.ok').read_text(encoding='utf8').split()
    assert np.isfinite(r).all() and np.min(r[:,0])>=0 and np.max(r[:,0])<=1
    assert int(m[-1])==int((r[0,0]<=.05).sum()),(path,m)
    return r,m[:4]
def inspect(first,second,stage,e):
    tags=same(first,second,'ext/'+stage+e+'.txt').splitlines()
    d=int(same(first,second,'ext/'+e+'.cfg').split()[3])
    mask=np.fromstring(same(first,second,'exclude'+e+'.txt'),sep=' ',dtype=np.int64)-1
    assert len(set(mask))==len(mask) and min(mask)>=0 and max(mask)<d
    ty='q' if stage=='bridge' else 'both'
    h=3 if ty=='q' else 6
    records=[]
    for i,rule in enumerate(['QL'] if h==3 else ['QL','voom']):
        records.append(dict(stage=stage,study=e,assay=rule,assays=len(tags),nativeCells=d*len(tags),
            enteredRows=0,referenceCalls=0,gainedCalls=0,lostCalls=0,differentCallSigns=0,
            discoverySize=0,discoveryMembership=0,discoverySign=0,
            maximumAdjustedError=0.,maximumEffectError=0.,maximumTestError=0.))
    for line in tags:
        k=line.split()[0]
        name='fit/'+stage+e+'_'+k+'_'+ty+'.bin'
        a,ha=raw(first/name,d,h);b,hb=raw(second/name,d,h)
        assert ha==hb and ha[:2]==[e,k] and int(ha[2])==len(line.split())-1
        for i,(r,u,w) in enumerate(zip(records,a,b)):
            maxima=np.abs(u-w).max(axis=1)
            for col,val in zip(['maximumAdjustedError','maximumEffectError','maximumTestError'],maxima):
                r[col]=max(r[col],float(val))
            l=u[0]<=.05;m=w[0]<=.05
            sn=np.sign(u[1])!=np.sign(w[1])
            r['enteredRows']+=int(ha[-1])
            r['referenceCalls']+=int(l.sum())
            r['gainedCalls']+=int((~l&m).sum())
            r['lostCalls']+=int((l&~m).sum())
            r['differentCallSigns']+=int((l&m&sn).sum())
            if k in {'D','0D'} and i==0:
                f=l&(u[1]!=0);g=m&(w[1]!=0)
                f[mask]=False;g[mask]=False
                r['discoverySize']+=int(f.sum())
                r['discoveryMembership']+=int((f^g).sum())
                r['discoverySign']+=int((f&g&sn).sum())
            elif k in {'D','0D'} and i==1:
                # Retain native voom diagnostics but do not attribute a QL discovery to voom.
                assert stage in {'hist','main'}
    for r in records:
        if r['assay']!='QL' or stage=='bridge':
            for col in ['discoverySize','discoveryMembership','discoverySign']:r[col]=None
    return records
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('reference',type=P)
    p.add_argument('second',type=P)
    p.add_argument('--output',type=P,default=P('checks/platform_native.csv'))
    p.add_argument('--available',action='store_true',help='Interim checks of complete groups only.')
    opt=p.parse_args()
    assert opt.reference.resolve()!=opt.second.resolve()
    if not __debug__ or sys.byteorder!='little':raise SystemExit('Use little endian and enable assertions.')
    out=[]
    for g,ids in SCHEME:
        for e in ids:
            if opt.available:
                tags=(opt.second/'ext'/(g+e+'.txt')).read_text(encoding='utf8').splitlines()
                mode='q' if g=='bridge' else 'both'
                if any(not (opt.second/'fit'/(g+e+'_'+k.split()[0]+'_'+mode+'.ok')).exists() for k in tags):continue
            r=inspect(opt.reference,opt.second,g,e)
            out.extend(r)
            print(g,e,r[0]['assays'],r[0]['gainedCalls'],r[0]['lostCalls'],r[0]['differentCallSigns'],flush=True)
    assert out
    if not opt.available:
        assert len(out)==18 and sum(r['assays'] for r in out if r['assay']=='QL')==986
        assert [r['discoverySize'] for r in out if r['discoverySize']!=None]==[5141,655,8582,0,175,0]
    opt.output.parent.mkdir(parents=True,exist_ok=True)
    with opt.output.open('w',encoding='utf8',newline='') as f:
        w=csv.DictWriter(f,list(out[0]),lineterminator='\n')
        w.writeheader();w.writerows(out)
    for assay in ('QL','voom'):
        subset=[r for r in out if r['assay']==assay]
        for k in list(out[0])[3:]:
            vals=[r[k] for r in subset if r[k]!=None]
            if vals:print(assay,k,max(vals) if k.startswith('maximum') else sum(vals))