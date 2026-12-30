"""Retrospective GSE67785 processing sensitivity, same 12 patients, first remote task."""
import transport as tr
from analysis56 import *
import subprocess
K=P('scratch/alternative').resolve();K.mkdir(exist_ok=True,parents=True)
for d in ['ext','fit']:(K/d).mkdir(exist_ok=True)
a,t='66511','67785'
tr.data={e:tr.specs(e) for e in (a,t)}
si,ti,ai,mid,test,aux=tr.args(t,a,'remote')
q=tr.forecasts(t,a,'remote')
tr.inputs=P('psoriasis/alt')
tr.data[t]=tr.specs(t)
s2,t2,_,_,talt,_=tr.args(t,a,'remote')
assert np.array_equal(test,talt)
with tr.m.chdir(V/'base52'):mask=tr.markerindex(tr.data[t][2])[1]
np.savetxt(K/('exclude'+t+'.txt'),np.array(mask)+1,fmt='%d')
for ext in ['bin','cfg']:tr.shutil.copyfile(tr.inputs/(t+'.'+ext),K/f'ext/{t}.{ext}')
(K/f'ext/validation{t}.txt').write_text('remote0Y '+' '.join(map(str,test[0]+1))+'\n')
if (V/'lib').exists():tr.shutil.copytree(V/'lib',K/'lib',dirs_exist_ok=True)
cmd=['Rscript','--vanilla',str(V/'base52/refit51.R'),'validation','0','1','q',t]
subprocess.run(cmd,env={**os.environ,'R_LIBS':str(V/'lib')},cwd=K,check=True)
both,i,j=np.intersect1d(si,s2,return_indices=True)
rows=[];ys=[]
for source,folder,genes in [('deposited',P('.'),ti[i]),('NCBI',K,t2[j])]:
    z=np.fromfile(folder/f'fit/validation{t}_remote0Y_q.bin').reshape(3,-1)[:,genes]
    y=((z[0]<=.05)&(z[1]*tr.m.F['sg'][both]>0)).astype(float);ys.append(y)
    for k in baselines:
        rows.append(dict(source=source,method=k,shared=len(y),calls=y.sum(),**score(q[k][0][:,i],y)))
for row in rows:row['flipped']=np.sum(ys[0]!=ys[1])
save(rows,'processing')

