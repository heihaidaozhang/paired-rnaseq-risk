"""Check a forecast comparison without access to individual full-panel calls."""
import json,sys,argparse
import numpy as np
from theory.crossing import bounds
def compare(obj):
    z=bounds(**obj)
    eps=1e-10
    def outcome(lo,hi,a):
        if hi < -eps and a < -eps:return 'candidate'
        if lo > eps and a > eps:return 'reference'
        if (lo >= -eps or a >= -eps) and (hi <= eps or a <= eps):return 'no strict joint winner'
        return 'unresolved'
    z['half_joint']=outcome(z['b_half'],z['b_half'],z['a_half'])
    for k in ['count','overlap']:
        z[k+'_joint']=outcome(z['b_'+k+'_min'],z['b_'+k+'_max'],z['a_full'])
    return z
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('file',nargs='?',default='example.json')
    with open(parser.parse_args().file,encoding='utf-8') as f: obj=json.load(f)
    print(json.dumps(compare(obj),indent=2))
