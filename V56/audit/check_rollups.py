"""Rebuild tables from verified individual rows after all scoring has finished."""
from recompute import ROOT,HERE,HIST,TASKS,EPS,rows,compare,V
from collections import defaultdict
from statistics import mean
import hashlib,json


def main():
    locks=(ROOT/'locks/predictions.sha256').read_text().splitlines()
    for line in locks:
        digest,key=line.split('  ')
        path=V/key[4:] if key.startswith('V55/') else ROOT/key
        assert hashlib.sha256(path.read_bytes()).hexdigest()==digest,key
    def table(name):
        return rows(ROOT/'results'/(name+'.csv'))
    summaries=table('summary')
    contrasts=table('contrasts')
    def grouped(records,keys):
        bykey={tuple(r[k] for k in keys):r for r in records}
        assert len(records)==len(bykey)
        return bykey
    keys=('design','study','draws','method')
    sm=grouped(summaries,keys)
    cc=grouped(contrasts,keys+('reference',))
    stats={}
    tasks=[('historic',e,e) for e in HIST]+TASKS
    for design,e,_ in tasks:
        values=defaultdict(dict)
        for r in table('scores'+design+e):
            values[r['method']][int(r['draw'])]=r
        assert len(values)==12 and all(len(t)==24 for t in values.values())
        for name,bydraw in values.items():
            for m in (1,24):
                key=(design,e,str(m),name)
                group=[bydraw[id] for id in range(1,m+1)]
                metrics={}
                for k in group[0]:
                    if k in ('study','design','draw','method'):
                        continue
                    valid=[float(v[k]) for v in group if v[k]]
                    metrics[k]=mean(valid) if valid else float('nan')
                compare(sm.pop(key),metrics,stats)
                for ref in ('Gene','Main','Stack','Ensemble','Projected'):
                    deltas=[]
                    for r in group:
                        target=values[ref][int(r['draw'])]
                        deltas.append([float(r[k])-float(target[k]) for k in ('brier','mae')])
                    b,a=map(mean,zip(*deltas))
                    results=dict(dB=b,dA=a,win=sum(max(t)<-EPS for t in deltas),loss=sum(min(t)>EPS for t in deltas))
                    compare(cc.pop(key+(ref,)),results,stats)
    assert not cc and not sm
    out=dict(lock_hashes=len(locks),summary_rows=len(summaries),contrast_rows=len(contrasts),max_errors=stats)
    report=json.dumps(out,indent=2)
    (HERE/'rollups.json').write_text(report+'\n')
    print(report)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    main()
