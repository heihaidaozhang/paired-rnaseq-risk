"""Panel-level contrasts and within-assignment sharp sensitivity bounds."""
from design import *
from theory.crossing import summarize
EPS=1e-10
def change(a,b):
    return np.sign(a)*np.sign(b)<0 and min(abs(a),abs(b))>EPS
def outputs(e,x,rows,f,bounds,base):
    o=[];contr=[];cert=[]
    for i,u in enumerate(rows):
        meta=dict(study=e,assignment=i+1,disjoint=int(i==0 or i>=12))
        q=np.fromfile(base/f'{e}_{i+1}.bin').reshape(3,8,-1)[:,:,x['ti']]
        sg=m.F['sg'][x['si']]
        for typ,qi,ef,cutoff,threshold in [('QL',3,2,.05,0),('voom',6,5,.05,0),('strict',3,2,.01,0),('relaxed',3,2,.10,0),('effect',3,2,.05,1),('common',7,2,.05,0)]:
            y=((q[:,qi]<=cutoff)&(q[:,ef]*sg>0)&(abs(q[:,ef])>=threshold)).astype(float)
            lo,hi=bounds[i];u=y.mean(1)
            dct={**meta,'endpoint':typ}
            for name in f:
                if typ!='QL' and name not in ['Gene','Main']:continue
                p=f[name][i]
                b=np.mean(p*p)-2*y@p.mean(0)/len(sg)+u
                a=abs(p.mean(1)-u[:,None]).mean(1)
                if name=='Gene':b0=b;a0=a
                else:
                    db=b-b0;da=a-a0
                    qb,qa=db[:2].mean(),da[:2].mean()
                    d=(p-f['Gene'][i]).mean(0);h=y[2]-y[:2].mean(0)
                    rate=-2*d.mean()*h.mean()
                    cov=-2*np.mean((d-d.mean())*(h-h.mean()))
                    assert abs(db[2]-qb-rate-cov)<1e-10
                    rec=dict(**dct,method=name,db6=qb,da6=qa,db12=db[2],da12=da[2],
                        dbA=db[0],dbB=db[1],daA=da[0],daB=da[1],
                        reverse=int(min(qb,qa)>EPS and max(db[2],da[2]) < -EPS),
                        strict=int(min(*db[:2],*da[:2])>EPS and max(db[2],da[2]) < -EPS),
                        opposite=int(max(qb,qa)<-EPS and min(db[2],da[2])>EPS),
                        flipB=int(change(qb,db[2])),flipA=int(change(qa,da[2])),
                        gap=d.mean(),yield6=u[:2].mean(),yield12=u[2],rate_term=rate,alignment=cov,change=db[2]-qb,
                        predicted_gain=int((db[2]-qb)*d.mean() < -EPS))
                    contr.append(rec)
                    if name=='Main':
                        z=summarize(p,f['Gene'][i],*y)
                        assert abs(z['b_full']-db[2])+abs(z['b_half']-qb)<1e-10 and z['reversed']==rec['reverse']
                        cert.append({**dct,**z})
                if typ=='QL':
                    for j,role in enumerate(['A','B','full']):
                        auc,ap,p100,lift=rankmetrics(p,y[j])
                        o.append(dict(**meta,method=name,role=role,n=len(sg),count=int(y[j].sum()),observed=u[j],forecast=p.mean(),
                            brier=b[j],mae=a[j],bias=p.mean()-u[j],auc=auc,ap=ap,p100=p100,lift=lift,
                            covered=int(lo<=y[j].sum()<=hi),moved=int(abs(f['SafeGene'][i]-f['Gene'][i]).max()>EPS)))
    return o,contr,cert
def summarize_rows(f):
    summary=[]
    for (e,method,endpoint),x in f.groupby(['study','method','endpoint']):
        for scope,t in [('first',x[x.assignment==1]),('repeat',x[x.assignment<=12]),('separate',x[x.disjoint==1])]:
            a=t.mean(numeric_only=True)
            summary.append(dict(study=e,method=method,endpoint=endpoint,scope=scope,N=len(t),
                **{k:a[k] for k in ['db6','da6','db12','da12','yield6','yield12','gap','rate_term','alignment','change']},
                **{k:int(t[k].sum()) for k in ['reverse','strict','opposite','flipB','flipA','predicted_gain']},
                flippedB=int(change(a.db6,a.db12)),flippedA=int(change(a.da6,a.da12)),
                mean_dual=int(min(a.db6,a.da6)>EPS and max(a.db12,a.da12)<-EPS),
                mean_opposite=int(max(a.db6,a.da6)<-EPS and min(a.db12,a.da12)>EPS)))
    return summary
def run(es,fun,base,folder,plan):
    table=[[],[],[]]
    hashes=pd.read_csv(P(plan)/'predictions.csv',dtype={'study':str})
    for e in es:
        x,rows,f,bounds=fun(e)
        for z in hashes[hashes.study==e].itertuples():
            assert m.digest(f[z.method][z.assignment-1].round(10).astype('<f8'))==z.digest
        for target,extras in zip(table,outputs(e,x,rows,f,bounds,base)):target.extend(extras)
        print(e,'scored',flush=True)
    for k,v in zip(['scores','contrasts','bounds','summary'],table+[summarize_rows(pd.DataFrame(table[1]))]):
        save(v,P(folder)/(k+'.csv'))
if __name__=='__main__':run(studies,predict,P('private'),'results','plan')
