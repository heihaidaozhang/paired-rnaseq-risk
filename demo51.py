from external51 import *
from fetch51 import download
P('geo').mkdir(exist_ok=True)
P('ext').mkdir(exist_ok=True)
download('93326')
for line in P('new51.lock').read_text().splitlines():
    h,f=line.split('  ',1)
    if f.startswith('geo/') and '93326' in f:assert digest(f)==h
prep('93326')
a=meta('93326')
k=a[a.library=='NuGEN'].pivot(index='patient id',columns='compartment',values='title').dropna().sort_index()
assert len(k)==66
pd.DataFrame(dict(end=k.Epithelium,start=k.Stroma)).to_csv('demo_pairs.csv',index=False)
z=np.load('ext/test93326.npz')
np.savetxt('demo_layout.csv',1+np.vstack([z['D'],z['A'][0]]),fmt='%d',delimiter=',')

