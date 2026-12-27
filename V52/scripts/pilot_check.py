"""Historical pilots, identical resources and discovery-only prioritisation.
Post hoc illustration. All targets are from earlier frozen evaluations.
"""
from pathlib import Path as P
from score import logistic,score_predictions,persist,get_list
from secondary import read,groups
from atopic import ad
import numpy as np,pandas as pd,sys
from scipy.stats import rankdata
K=100
def extract():
 def load(t):
    p=P('fit/hist154200_'+t+'_both.bin')
    assert p.with_suffix('.ok').exists()
    return np.fromfile(p,dtype='<f8').reshape(6,-1)
 d=load('D');g,s=get_list('154200',d,.05)
 assert len(g)==5141
 X=np.stack([load('P'+str(k))[:,g] for k in range(14)])
 origin=read('244679')[0]
 assert np.max(np.abs(logistic(X[:,2]*s)-origin))<5e-12
 a=np.abs(d[2,g]);w=logistic(X[:,5]*s)
 assert np.isfinite(a).all() and np.isfinite(w).all()
 np.savez_compressed('replay/pilot_checks.npz',discovery=a,voom=w)
def top(A):
 # Fraction with position in the top K, averaging all ways to break a tied score.
 above=rankdata(-A,axis=1,method='min')-1
 ties=rankdata(-A,axis=1,method='max')-above
 F=np.clip((K-above)/ties,0.,1.)
 assert np.allclose(F.sum(1),K)
 return F
def count_2(A,Y):
 out=[]
 for row in A:
    c=sorted(row,reverse=True)[K-1]
    q=row>c
    part=(K-int(q.sum()))/int((row==c).sum())
    out.append(Y[:,q].sum(1)+part*Y[:,row==c].sum(1))
 return np.mean(out)
def report():
 v=np.load('replay/pilot_checks.npz')
 table=pd.read_csv('results/transfer_summary.csv')
 entries=[];total=[]
 for key,view in groups+[(x,'followup') for x in ad]:
    study=int(key[:6])
    F,_,ix,Y=read(key)
    base=table[(table.study==study)&(table.view==view)].iloc[0]
    for name,A in [('discovery',v['discovery'][None,ix]),('QL',F[:,ix]),('voom',v['voom'][:,ix])]:
        assert A.shape[1]==len(ix)
        W=top(A)
        rate=(Y@W.mean(axis=0)).mean(axis=1)
        assert abs(rate[0]-count_2(A,Y[0]))<1.e-10
        pred=np.nan if name=='discovery' else np.mean((A*W).sum(1))
        unit=[]
        for j,Z in enumerate(Y):
            # For discovery use ranks only. Its statistic is not a probability.
            info=score_predictions(A,Z,False)
            x=dict(study=study,view=view,rule=name,draw=j+1,mapped=len(ix),panels=len(Z),
               pilotCount=len(A),rankLoss=info['rankLoss'],validRank=info['validRank'],
               brier=np.nan if name=='discovery' else info['brier'],shortlist=K,
               expectedCalls=pred,observedCalls=rate[j],uniformCalls=Z.mean()*K,shortlistError=pred-rate[j])
            unit.append(x);entries.append(x)
            if name=='QL' and j==0:
                assert max(abs(x[k]-base[k]) for k in ['brier','rankLoss','validRank'])<1e-12
        u=pd.DataFrame(unit)
        x={k:z for k,z in unit[0].items() if k!='draw'}
        for c in ['observedCalls','rankLoss','brier']:
            x[c+'Min']=u[c].min();x[c+'Max']=u[c].max()
        total.append(x)
 a=pd.DataFrame(entries);b=pd.DataFrame(total)
 assert len(a)==576 and len(b)==24
 for frame in [a,b]:
    keys=['study','view']+(['draw'] if 'draw' in frame else [])
    for control in ['discovery','voom']:
        f=frame[frame.rule==control].set_index(keys)
        for measure in ['observedCalls','rankLoss','brier']:
            if measure=='brier' and control=='discovery':continue
            frame[measure+'Vs'+control.title()]=frame[measure]-f.loc[frame.set_index(keys).index,measure].to_numpy()
 persist(a,'shortlist_draws');persist(b,'shortlist_summary')
 print(b[['study','view','rule','observedCalls','expectedCalls','rankLoss','brier']].round(4).to_string(index=False))
if __name__=='__main__':
 if 'extract' in sys.argv:extract()
 report()
