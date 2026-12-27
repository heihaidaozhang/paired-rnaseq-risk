"""Exchange realised BH critical values. No recalibration or alternative calls."""
from pathlib import Path as P
import pandas as pd
import numpy as np,sys,subprocess
from score import persist
from secondary import read
from skin_diagnostics import keys
def extract():
 z=pd.read_csv('checks/bh_fit.csv',dtype={'study':str})
 src=np.load('source/frozen_predictions.npz')
 out=[];direct={}
 def nominal(e,tag,rows,sign,original):
    r=z[(z.study==e)&(z.tag==tag)].iloc[0]
    val,sg=np.fromfile(f'work/boundary{e}_{tag}.bin',dtype='<f8').reshape(2,-1)[:,rows]
    c=.05*int(r.rejections)/int(r.tested)
    assert abs(c-r.critical)<1e-13
    def observations(c0):
        return ((sg*sign>0)&(val<=c0))
    assert np.array_equal(observations(c),original)
    return int(r.tested),int(r.rejections),c,lambda x:int(observations(x).sum())
 def add(e,name,i,j,G,s,t):
    ms,rs,cs,a=s;mt,rt,ct,b=t
    out.append(dict(study=e,view=name,sourcePanel=i+1,targetPanel=j+1,genes=G,
        sourceTested=ms,sourceSig=rs,targetTested=mt,targetSig=rt,
        sourceSelf=a(cs),targetAtSource=b(cs),sourceAtTarget=a(ct),targetSelf=b(ct)))
 for key,name in keys:
    e=key[:6];pref=key[6:]
    _,lab,si,obs=read(key)
    sg=src['sg'][si];ti=np.load('work/map'+e+'.npz')['ti']
    org=[nominal('154200',f'Y{i}',src['ix'][si],sg,lab[i,si]) for i in range(14)]
    for j,o in enumerate(obs[0]):
        t=nominal(e,f'{pref}0Y{j}',ti,sg,o)
        if pref in ('P','A'):direct[pref]=t
        for i,s in enumerate(org):add(e,name,i,j,len(si),s,t)
 add('306437','psoriasis_vs_atopic',0,0,4504,direct['A'],direct['P'])
 assert len(out)==183
 pd.DataFrame(out).to_csv('replay/boundary_cells.csv',index=False,lineterminator='\n')
def report():
 z=pd.read_csv('replay/boundary_cells.csv')
 z['sourceC']=.05*z.sourceSig/z.sourceTested
 z['targetC']=.05*z.targetSig/z.targetTested
 z['sourceRate']=z.sourceSelf/z.genes
 z['targetRate']=z.targetSelf/z.genes
 z['curveAtSource']=(z.targetAtSource-z.sourceSelf)/z.genes
 z['curveAtTarget']=(z.targetSelf-z.sourceAtTarget)/z.genes
 z['boundaryOnSource']=(z.sourceAtTarget-z.sourceSelf)/z.genes
 z['boundaryOnTarget']=(z.targetSelf-z.targetAtSource)/z.genes
 z['boundary']=(z.boundaryOnSource+z.boundaryOnTarget)/2
 z['curve']=(z.curveAtSource+z.curveAtTarget)/2
 z['shift']=z.targetRate-z.sourceRate
 for j in [z.boundary+z.curve,z.boundaryOnTarget+z.curveAtSource,z.boundaryOnSource+z.curveAtTarget]:
    assert np.max(abs(j-z['shift']))<1e-13
 assert np.all((z.targetC-z.sourceC)*z.boundary>=-1e-15)
 diag=pd.read_csv('results/transfer_summary.csv',float_precision='round_trip')
 out=[]
 for (e,name),a in z.groupby(['study','view'],sort=False):
    cols=['sourceC','targetC','sourceRate','targetRate','curveAtSource','curveAtTarget','boundaryOnSource','boundaryOnTarget','curve','boundary','shift']
    r=dict(study=e,view=name,comparisons=len(a),**a[cols].mean().to_dict())
    if name!='psoriasis_vs_atopic':
        row=diag[(diag.study==e)&(diag.view==name)].iloc[0]
        assert abs(row.historyRate-r['sourceRate'])<1e-13 and abs(row.meanY-r['targetRate'])<1e-13
        r.update(sourceMinusForecast=row.historyRate-row.meanP,targetMinusForecast=row.meanY-row.meanP)
        assert abs(r['sourceMinusForecast']+r['curve']+r['boundary']+row.bias)<1e-13
    else:
        q=diag[diag.study==306437].set_index('view').meanY
        assert abs(r['sourceRate']-q['atopic'])<1e-13 and abs(r['targetRate']-q['psoriasis'])<1e-13
    out.append(r)
 x=pd.DataFrame(out)
 persist(z,'boundary_pairs');persist(x,'boundary_summary')
 print(x[['study','view','sourceC','targetC','curve','boundary','shift']].round(6).to_string(index=False))
def raw():
 subprocess.run(['Rscript','scripts/boundary.R'],check=True)
 extract()
if __name__=='__main__':
 if '--raw' in sys.argv:raw()
 elif '--extract' in sys.argv:extract()
 report()
