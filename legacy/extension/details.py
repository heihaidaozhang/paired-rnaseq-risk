from analysis50 import *
def main():
    data=pd.read_csv('cache/blocks.csv')
    data=data.query("alpha==.05 and endpoint=='edgeR' and rows>0")
    checks=[];items=[]
    for _,r in data.iterrows():
        n=int(r.m)
        p,y=[r[[f'{l}{i}' for i in range(n)]].to_numpy(float) for l in 'py']
        b,d,u,f=edges(p,y)
        h=(overlap(n)[0]*u).sum(1)/overlap(n)[0].sum(1)
        rsq=np.mean(u*h)
        var=np.mean(u**2)-rsq
        t=terms(p,y)
        np.testing.assert_allclose(rsq-var,scores(p,y)['zero']-scores(p,y)['signed'],atol=1e-13)
        for k in range(2,n-1):
            direct_gain=direct(p,y,k)
            estimate=theory(t,k)
            checks.append(dict(study=r.study,role=r.role,draw=r.draw,k=k,computed=direct_gain,identity=estimate,error=abs(estimate-direct_gain)))
        items.append(dict(study=r.study,role=r.role,draw=r.draw,rows=r.rows,meanP=p.mean(),meanY=y.mean(),R=u.mean(),Rsq=rsq,varU2=var,zeroMinusSigned=rsq-var,**t))
    save('identity',checks)
    assert max(x['error'] for x in checks)<1.e-12
    small=pd.DataFrame(items)
    save('zero',items)
    grouped=small.groupby(['role','study']).mean(numeric_only=True).drop(columns=['draw','cRatio'])
    grouped['ratio']=grouped.c/grouped.v
    grouped.to_csv(out/'components.csv')
    a=pd.read_csv('results/budget.csv').query("alpha==.05 and endpoint=='edgeR' and k==2")
    a=a.assign(positive=a.observed>1e-14,negative=a.observed< -1e-14,flat=a.observed.abs()<=1e-14,predPositive=a.predicted>1e-14,predFlat=a.predicted.abs()<=1e-14)
    a['tolHit']=(a.positive==a.predPositive)&(a.flat==a.predFlat)
    a['bothFlat']=a.flat & a.predFlat
    a['alwaysRawSign']=a.negative
    a[['role','study','positive','negative','flat','predPositive','predFlat','tolHit','bothFlat','alwaysRawSign']].groupby(['role','study']).sum().to_csv(out/'sign_counts.csv')
    print('Verified',len(checks),'curves at single budgets and',len(items),'zero decompositions')
if __name__=='__main__':main()

