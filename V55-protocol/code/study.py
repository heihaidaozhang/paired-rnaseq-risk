from model import *
def predict_dump(x,pars):
    e=x['e'];th,co=pars
    scores=predict(x,th,co)
    path=W/('forecasts'+e+'.npz')
    np.savez(path,**scores)
    dump(W/('plan'+e+'.txt'),''.join('d%dY '%j+' '.join(str(t+1) for t in a)+'\n' for j,(a,b) in enumerate(x['runs'])))
    proof=[dict(study=e,method=m,digest=digest(y.round(10).astype('<f8'))) for m,y in scores.items()]
    save(proof,'digest'+e)
    save(x['split'],'splits'+e)
    # Store only summary forecasts in published result tables.
    save([dict(study=e,draw=i+1,method=m,rate=t.mean()) for m,y in scores.items() for i,t in enumerate(y)],'predicted'+e)
def learn():
    data={}
    for e in L:
        x=prepare(e);x['y']=old_labels(x);data[e]=x
        print('Rebuilt',e,x['features'][:,:3].mean(0),flush=True)
    out=[]
    for hold in [[L[0]],[L[1]],[L[2]],L[3:],[]]:
        key='-'.join(hold) or 'All'
        pars=fit([v for e,v in data.items() if e not in hold])
        th,co=pars
        for name,vec in {**co,**{'breaks'+str(j):v for j,v in th.items()}}.items():
            out.append(dict(omitted=key,term=name,**{'b'+str(j):b for j,b in enumerate(vec)}))
        for e in hold:predict_dump(data[e],pars)
        print('trained with omission',key,flush=True)
    save(out,'parameters')
def params():
    a=pd.read_csv(R/'parameters.csv',float_precision='round_trip').query("omitted=='All'")
    d={r[1]:np.array([x for x in r[2:] if pd.notna(x)]) for r in a.itertuples(index=False,name=None)}
    th={j:d.pop('breaks'+str(j)) for j in [1,2]}
    return th,d
def score(e,y,scope):
    out=[];q=np.load(W/('forecasts'+e+'.npz'))
    for name in q.files:
        p=q[name]
        assert (p.shape[0],p.shape[1],p.shape[2])==(24,14,y.shape[1]) and set(np.unique(y))<={0,1}
        for j,(s,h) in enumerate(zip(p,y)):
            k=h.sum()
            d=s.mean(1)-h.mean()
            auc=(rankdata(s,axis=1).mean(0)@h-k*(k+1)/2)/(k*(len(h)-k)) if 0<k<len(h) else np.nan
            out.append(dict(study=e,scope=scope,method=name,draw=j+1,observed=h.mean(),forecast=s.mean(),brier=np.mean((s-h)**2),mae=abs(d).mean(),bias=d.mean(),auc=auc))
    save(out,'scores'+e)
    u=pd.DataFrame(out);print(e,u.query("draw==1")[['method','forecast','observed','brier','mae','auc']].round(5).to_string(index=False))
def legacy():
    learn()
    for e in L:
        x=prepare(e)
        score(e,old_labels(x),'retrospective')
if __name__=='__main__':legacy()