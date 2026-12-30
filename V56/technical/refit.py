from pathlib import Path
import sys, collections, re, os, subprocess
import numpy as np
root=Path(__file__).resolve().parent
base=Path(sys.argv[1]).resolve()
os.chdir(root)
private=Path('private')
private.mkdir(exist_ok=True)
def material(e):
    groups=collections.defaultdict(lambda:collections.defaultdict(list))
    lines=(base/'skin'/f'I{e}.txt').read_text(encoding='utf8').split('^SAMPLE = ')[1:]
    for z in lines:
        d=dict(re.findall('!Sample_characteristics_ch1 = ([^:]+): (.*)',z))
        if e=='330551':
            if d['time']=='Visit 3/BL':
                key=int(re.fullmatch(r'Patient (\d+)',d['patient'])[1])
                groups[key][d['tissue type']].append(re.search(r', Biopsy (Gene|Hist),',z)[1])
        elif d['visit_id']=='01' and d['subject_id'].startswith('AD_'):
            groups[d['subject_id']][d['skin type']].append(d['anatomic_region'])
    keep=[]
    for k,q in sorted(groups.items()):
        if len(q)==2:
            keep.append(q['Lesion']==q['Non Lesion']==['Gene'] if e=='330551' else bool(set(q['LS'])&set(q['NL'])))
    assert (len(keep),sum(keep))=={'330551':(19,15),'193309':(27,24)}[e]
    return np.array(keep)
def extras():
    for e in ['330551','193309']:
        keep=material(e)
        rng=np.random.default_rng(540000+int(e))
        rows=[]
        for j,s in enumerate((base/'ext'/f'validation{e}.txt').read_text().splitlines()):
            ix=rng.permutation(len(keep))
            assert (ix[:12]+1).tolist()==[int(k) for k in s.split()[1:]]
            clean=ix[keep[ix]][:12]
            rows.append('d%dY '%j+' '.join(str(i+1) for i in clean))
        (private/f'strict{e}.txt').write_text('\n'.join(rows)+'\n')
if __name__=='__main__':
    env=dict(os.environ,LANG='en_US.UTF-8',LC_ALL='en_US.UTF-8',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1')
    extras()
    workers=int(os.getenv('WORKERS','3'))
    for mode in sys.argv[2:] or ['native','extra']:
        assert mode in ['native','extra']
        handles=[subprocess.Popen(['Rscript','--vanilla','rawp.R',str(base),str(i),str(workers),mode],env=env) for i in range(workers)]
        assert all(h.wait()==0 for h in handles)
