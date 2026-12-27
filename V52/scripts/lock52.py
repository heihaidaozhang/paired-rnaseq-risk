"""Internal registration. No public time attestation. Run after input QC and before fitting."""
import json,sys,hashlib
from pathlib import Path as P
from pairing import *
from seal import *
def verifyInputs():
 check('plan/V51.sha256');check('plan/Protocol.sha256');check('plan/Source.sha256')
 assert digest(P('refit51.R'))==digest(P('frozen/v51/refit51.R'))
 assert digest(P('random43.txt'))==digest(P('frozen/v51/random43.txt'))
def lock():
 verifyInputs()
 assert not list(P('fit').glob('[!h]*.ok')) and not list(P('fit').glob('[!h]*.bin'))
 assert not P('plan/Analysis.sha256').exists()
 audit()
 seen=set();allQ=[];frozen=[]
 for e in series:
    f=json.loads(P(f'work/qc{e}.json').read_text());allQ.append(f)
    j=P(f'work/columns{e}.txt').read_text().splitlines()
    assert not set(j)&seen;seen.update(j)
    df=pd.read_csv(f'work/pairs{e}.csv',dtype=str)
    assert f['n']==len(df) and f['cols']==len(j)==len(set(j))==2*len(df)
    assert P(f'ext/{e}.bin').stat().st_size==8*f['n']*f['rows']
    design=np.load(f'work/design{e}.npz')
    assert all(len(np.unique(a))==a.size for a in design['A'])
    if e in cohorts:
        assert all(not set(design['D'])&set(a.ravel()) for a in design['A'])
        assert design['A'].shape==(8,8,12)
        assert len(design['redraw'])==24 and all(len(np.unique(a))==108 for a in design['redraw'])
        assert f['main']==129 and f['redraw']==408 and f['influ']==144
    else:assert f['coverage']>=.50 and len(design['A'])==24
    frozen.extend([P('metadata/'+t+e+'.txt') for t in 'IS']+[counts_path(e),P('exclude'+e+'.txt')])
    frozen.extend([p for p in P('work').glob('*'+e+'.*') if p.is_file()])
 pd.DataFrame(allQ).to_csv('results/input_qc.csv',index=False,lineterminator='\n')
 frozen+=[P('scripts/'+t+'.py') for t in ['source','score','prepare','transfer','pairing','inventory','describe','retrieve','preflight','xlsx','seal','lock52','compute']]
 frozen+=list(P('ext').glob('*'))+[P(k) for k in ['plan/Protocol.sha256','plan/Source.sha256','results/input_qc.csv','results/cohorts.csv','plan/Roster.md','refit51.R','random43.txt','geo/gene.gz','plan/Analysis.utc']]
 P('plan/Analysis.utc').write_text(stamp())
 seal(frozen,'plan/Analysis.sha256')
 print('Distinct raw expression columns',len(seen))
if __name__=='__main__':
 if '--check' in sys.argv:verifyInputs();check('plan/Analysis.sha256')
 else:lock()
