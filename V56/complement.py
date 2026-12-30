"""Check each paired change on the complementary six people. Retrospective."""
import transport as tr
from analysis56 import *
import subprocess,shutil
K=P('scratch/complement').resolve();K.mkdir(exist_ok=True,parents=True)
for d in ['ext','fit']:(K/d).mkdir(exist_ok=True)
tr.data={e:tr.specs(e) for e in [tr.e1,tr.e2,tr.e3]}
tr.verify()
if (V/'lib').exists():shutil.copytree(V/'lib',K/'lib',dirs_exist_ok=True)
for t,a,design in tr.pairs:
    if design=='local6':continue
    for k in ['exclude'+t+'.txt','ext/'+t+'.bin','ext/'+t+'.cfg']:shutil.copyfile(k,K/k)
    test=tr.args(t,a,design)[4]
    other=test[:,:6] if design=='remote' else test[:,6:]
    (K/f'ext/validation{t}.txt').write_text(''.join('other'+str(i)+'Y '+' '.join(map(str,u+1))+'\n' for i,u in enumerate(other)))
cmd=['Rscript','--vanilla',str(V/'base52/refit51.R'),'validation']
workers=[subprocess.Popen(cmd+[str(i),'3','q',*tr.data.keys()],env={**os.environ,'R_LIBS':str(V/'lib')},cwd=K) for i in range(3)]
assert [w.wait() for w in workers]==[0]*3
rows=[];parts=[]
for t,a,design in tr.pairs:
    if design=='local6':continue
    si,ti,ai,mid,tests,aux=tr.args(t,a,design)
    f=tr.forecasts(t,a,design)
    for i in range(24):
        def calls(folder,k):
            z=np.fromfile(folder/f'fit/validation{t}_{k}{i}Y_q.bin').reshape(3,-1)[:,ti]
            return ((z[0]<=.05)&(z[1]*tr.m.F['sg'][si]>0)).astype(float)
        y12=calls(P('.'),design)
        y1=calls(P('.') if design=='remote' else P('scratch/nested'),'local6' if design=='remote' else 'half')
        y2=calls(K,'other')
        for arm,y in enumerate([y1,y2]):
            delta=(f['Main'][i]-f['Gene'][i]).mean(0)
            a1=-2*np.mean(delta*(y12-y));a2=-2*np.mean(delta)*(y12-y).mean()
            parts.append(dict(study=t,draw=i+1,half=arm,added=int(((y12-y)>0).sum()),removed=int(((y12-y)<0).sum()),change=a1,rate_term=a2,alignment=a1-a2))
        for name in ['Gene','Projected','Main','Ensemble','Stack']:
            p=f[name][i]
            for y,label in [(y2,'other'),(y1,'initial'),(y12,'full')]:
                rows.append(dict(study=t,draw=i+1,half=label,method=name,rate=y.mean(),forecast=p.mean(),mae=abs(p.mean(1)-y.mean()).mean(),brier=((p-y)**2).mean()))
s=pd.DataFrame(rows);save(rows,'halves');save(parts,'parts')
keys=['study','draw','method']
b=s[s.half!='full'].groupby(keys)[['rate','forecast','mae','brier']].mean().reset_index()
u=s[s.half=='full'].set_index(keys)[['rate','forecast','mae','brier']].reset_index()
h=b.merge(u,on=keys,suffixes=['6','12'])
r=[]
for (t,j),z in h.groupby(['study','draw']):
    w=z.set_index('method')[['brier6','brier12','mae6','mae12']]
    for alt in ['Main','Projected','Ensemble','Stack']:
        d=w.loc[alt]-w.loc['Gene']
        r.append(dict(study=t,draw=j,comparison=alt,db6=d.brier6,da6=d.mae6,db12=d.brier12,da12=d.mae12,reverse=int(min(d.brier6,d.mae6)>EPS and max(d.brier12,d.mae12)<-EPS)))
x=pd.DataFrame(r);save(r,'reversals')
assert np.allclose((x[x.comparison=='Main'].db12-x[x.comparison=='Main'].db6),pd.DataFrame(parts).groupby(['study','draw']).change.mean(),atol=1e-10)
print(x.groupby(['study','comparison']).mean(numeric_only=True).round(5).to_string())
print(pd.DataFrame(parts).groupby('study').mean(numeric_only=True).to_string())

