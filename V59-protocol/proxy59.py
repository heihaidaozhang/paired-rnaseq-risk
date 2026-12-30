"""Literal implementation of protocol's pilot-specific proxy rate. Preserve run59.py."""
from run59 import *
def proxies(es):
    out=[]
    for e in es:
        for j,z in assignments(e):
            f=forecast(e,z['aux'])[12]
            for k in ['Median','QL','QLPlus','BlindFit']:
                ref=f[k].mean(axis=1)
                for metric in ['brier','mae']:
                    def risk(v,paired):
                        p=f[v]
                        if metric=='brier':return ((p-f[k])**2).mean()
                        return abs(p.mean(1)-(ref if paired else f[k].mean())).mean()
                    diff=lambda paired:risk('MainCal',paired)-risk('GeneCal',paired)
                    out.append(dict(study=e,assignment=j,loss=metric,rule='Proxy'+k,
                        original=choose(diff(False)),protocol=choose(diff(True)),oldgap=diff(False),gap=diff(True)))
    return pd.DataFrame(out)
if __name__=='__main__':
    save(proxies(H+[NEW]),'results/proxies.csv')
