"""Audit the two meanings of a proxy rate, using only auxiliary data. Never opens target or guide fits."""
from pathlib import Path
import csv, sys, os, hashlib
import numpy as np
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
import run59 as frozen
records = []
with (ROOT/"freeze/predictions.csv").open() as f:
    lock = {(int(r['assignment']), r['model']): r['sha256'] for r in csv.DictReader(f) if r['m']=='12'}
for study in [frozen.NEW, *frozen.H]:
    for draw, allocation in frozen.assignments(study):
        z = frozen.forecast(study, allocation["aux"])[12]
        rates = {k: v.mean(axis=1) for k,v in z.items()}
        if study==frozen.NEW:
            for k,v in z.items():
                assert hashlib.sha256(np.asarray(v.round(9),dtype='<f8').tobytes()).hexdigest()==lock[draw,k]
        for proxy in ["QL","QLPlus","BlindFit","Median"]:
            a,b = rates["GeneCal"], rates["MainCal"]
            v = rates[proxy]
            w = v.mean()
            local = np.mean(abs(b-v)-abs(a-v))
            pooled = np.mean(abs(b-w)-abs(a-w))
            implemented = frozen.costs(z["MainCal"],z[proxy])[1]-frozen.costs(z["GeneCal"],z[proxy])[1]
            assert abs(implemented-pooled)<1.e-12
            records.append(dict(study=study,assignment=draw,proxy=proxy,planned_margin=local,
                                locked_margin=pooled,planned_main=int(local < -1.e-10),locked_main=int(pooled < -1.e-10)))
with (ROOT/"results/proxy_definition.csv").open("w",encoding="utf8",newline="") as f:
    w=csv.DictWriter(f,list(records[0]),lineterminator="\n")
    w.writeheader()
    w.writerows(records)
for proxy in ["QL","QLPlus","BlindFit","Median"]:
    rr=[r for r in records if r['proxy']==proxy]
    changes=[(r["study"],r["assignment"]) for r in rr if r['planned_main']!=r['locked_main']]
    print(proxy,len(rr),changes,max(abs(r['planned_margin']-r['locked_margin']) for r in rr))
changes=[]
for i in range(0,len(records),4):
    rl=records[i:i+3]
    if (len(set(r['planned_main'] for r in rl))>1)!=(len(set(r['locked_main'] for r in rl))>1):
        changes.append((rl[0]['study'], rl[0]['assignment']))
print("Gate discrepancies:",changes)

