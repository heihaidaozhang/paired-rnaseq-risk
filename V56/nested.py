"""Post hoc paired perturbation of outcome size at fixed scores, on each 12-pair task."""
import transport as tr
from analysis56 import *
import subprocess,shutil
K=P('scratch/nested').resolve();K.mkdir(exist_ok=True,parents=True)
for d in ['ext','fit']:(K/d).mkdir(exist_ok=True)
tr.data={e:tr.specs(e) for e in [tr.e1,tr.e2,tr.e3]}
tr.verify()
e=tr.e3
if (V/'lib').exists():shutil.copytree(V/'lib',K/'lib',dirs_exist_ok=True)
for k in ['exclude63980.txt','ext/63980.bin','ext/63980.cfg']:shutil.copyfile(k,K/k)
test=tr.args(e,e,'local12')[4]
(K/'ext/validation63980.txt').write_text(''.join('half'+str(i)+'Y '+' '.join(map(str,u[:6]+1))+'\n' for i,u in enumerate(test)))
cmd=['Rscript','--vanilla',str(V/'base52/refit51.R'),'validation']
workers=[subprocess.Popen(cmd+[str(i),'2','q',e],env={**os.environ,'R_LIBS':str(V/'lib')},cwd=K) for i in range(2)]
assert [w.wait() for w in workers]==[0]*2
rows=[]
for t,a,design in tr.pairs:
    if design=='local6':continue
    si,ti,ai,mid,tests,aux=tr.args(t,a,design)
    f=tr.forecasts(t,a,design)
    if design=='remote':
        assert np.array_equal(tests[:,6:12],tr.args(t,t,'local6')[4])
        assert np.array_equal(si,tr.args(t,t,'local6')[0])
    for i in range(24):
        for size in [6,12]:
            k=design if size==12 else 'half' if t==e else 'local6'
            path=K if k=='half' else P('.')
            z=np.fromfile(path/f'fit/validation{t}_{k}{i}Y_q.bin').reshape(3,-1)[:,ti]
            y=((z[0]<=.05)&(z[1]*tr.m.F['sg'][si]>0)).astype(float)
            for name in ['Gene','Projected','Main','Ensemble','Stack']:
                p=f[name][i]
                rows.append(dict(study=t,draw=i+1,size=size,method=name,rate=y.mean(),mean=p.mean(),mae=abs(p.mean(1)-y.mean()).mean(),brier=((p-y)**2).mean(),meanpart=((p.mean(1)-y.mean())**2).mean()))
s=pd.DataFrame(rows)
assert s.groupby(['study','draw','method'])['mean'].nunique().max()==1
save(rows,'nested')
d=s.groupby(['study','size','method']).mean(numeric_only=True).reset_index()
save(d,'nested_summary')
print(d[d.method.isin(['Projected','Gene','Main'])].round(5).to_string(index=False))
