"""Deterministic synthetic fixtures. No study data or project parameters."""
import csv
from pathlib import Path
import numpy as np
from scipy.special import expit

HERE=Path(__file__).resolve().parent
rng=np.random.default_rng(59001)
G,N,K=500,15,90
names=[f"G{i:04d}" for i in range(G)]
donors=[f"D{i:02d}" for i in range(N)]
case=[s+"A" for s in donors]
control=[s+"B" for s in donors]


def emit(name,header,data):
    with (HERE/(name+".csv")).open("w",encoding="utf8",newline="") as h:
        w=csv.writer(h,lineterminator="\n")
        w.writerow(header)
        w.writerows(data)


def candidates(signal):
    noisy=signal+rng.normal(0,.9,len(signal))
    return np.round(np.column_stack((expit(1.3*noisy-1),expit(.6*signal+.55))),6)


strength=rng.uniform(-2,2,K)
direction=rng.choice([-1,1],K)
score=candidates(strength)
effect=np.concatenate([direction*np.maximum(0,strength+.7),np.zeros(G-K)])
mean=rng.lognormal(4,.7,(G,1))*rng.lognormal(0,.25,(G,N))
mu=np.hstack((mean*2**effect[:,None],mean))
x=rng.negative_binomial(10,10/(10+mu))
emit("counts",["gene"]+case+control,([g,*r] for g,r in zip(names,x)))
emit("pairs",["person","case","control"],zip(donors,case,control))
emit("forecasts",["gene","direction","Local","Context"],
     ([g,d,*p] for g,d,p in zip(names[:K],direction,score)))
rows=[]
for source in ("DevA","DevB","DevC"):
    for m in (4,8):
        signal=rng.normal(size=K)
        pred=candidates(signal)
        y=rng.binomial(1,expit(signal+np.log2(m/6)))
        rows.extend([source,f"panel{m}",m,g,v,*p] for g,v,p in zip(names,y,pred))
emit("development",["study","panel","size","gene","label","Local","Context"],rows)

