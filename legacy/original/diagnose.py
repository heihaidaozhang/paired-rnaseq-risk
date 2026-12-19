"""Separate calculations from block summaries. No imports from the original analysis."""
import numpy as np
import pandas as pd
from itertools import combinations
from pathlib import Path

cohorts = ('154200','190923','201284','96783')
def diagnostics():
    metrics, genes, folds = [], [], []
    for study in cohorts:
        b = np.load('blocks'+study+'.npz')
        labels = np.load('gene'+study+'.npz')['lab']
        p = b['P']
        J,m = p.shape
        width = len(b['ix'])
        for u,method in enumerate(('edgeR','voom')):
            y = b[method]
            f = np.unpackbits(labels[:,u],axis=1)[:,:width].reshape(J,m,width)
            np.testing.assert_array_equal(f.mean(axis=2),y)
            total = y.var(axis=1,ddof=1)
            diagonal = f.var(axis=1,ddof=1).mean(axis=1)/width
            genes.append([study,method,width,J*m,p.mean(),y.mean(),int((y==0).sum()),
                          total.mean(),diagonal.mean(),(total-diagonal).mean(),
                          1-diagonal.mean()/total.mean() if total.mean() else np.nan,
                          (total>diagonal).sum(),J])
            # A distinct formula for U based on forecast variance and a cross product of residuals.
            def pair(i,j):
                return (p[:,i]-y[:,i])*(p[:,j]-y[:,j])+.5*(p[:,i]-p[:,j])**2
            records = {}
            for i,j in combinations(range(m),2):
                U = pair(i,j)
                B = .5*((p[:,i]-y[:,j])**2+(p[:,j]-y[:,i])**2)
                H = np.mean([pair(a,c) for a,c in combinations(sorted(set(range(m))-{i,j}),2)],axis=0)
                value = dict(raw=B,signed=U,zero=np.zeros_like(U),half=(B+U)/2,
                             plus=np.maximum(0,U),varP=.5*(p[:,i]-p[:,j])**2)
                # U and H are independent under the superpopulation model, conditional on discovery.
                for key,A in value.items():
                    records.setdefault(key,[]).append(np.stack([(A-H)**2,A*A+(U-2*A)*H,
                                                                 (B-H)**2-(A-H)**2,H*H-U*H]))
            for key,values in records.items():
                partition = np.mean(values,axis=0)
                disagreement,adjusted,gain,noise = partition.mean(axis=1)
                assert abs(disagreement-adjusted-noise)<1e-14
                metrics.append([study,method,key,disagreement,noise,adjusted,gain])
                if key=='signed':
                    for j,x in enumerate(partition[2]):
                        folds.append([study,method,j+1,x,(J*gain-x)/(J-1)])
    for name,rows,header in [
            ('feature_variation',genes,'study endpoint rows blocks meanP meanY empty total diagonal offDiagonal offDiagonalShare positiveOffDiagonalDraws draws'),
            ('absolute_loss',metrics,'study endpoint method disagreement referenceVariance estimatedMSE gain'),
            ('partition_gain',folds,'study endpoint partition gain omitPartition')]:
        pd.DataFrame(rows,columns=header.split()).to_csv(name+'.csv',index=False)
    a=pd.read_csv('absolute_loss.csv').sort_values(['study','endpoint','method'])
    b=pd.read_csv('scores48.csv').sort_values(['study','endpoint','method'])
    np.testing.assert_array_equal(a.iloc[:,:3],b.iloc[:,:3])
    np.testing.assert_allclose(a[['disagreement','gain']],b[['mse','gain']],rtol=0,atol=1e-13)
    print('Verified 48 pairs of losses and gains')

if __name__=='__main__':
    diagnostics()


