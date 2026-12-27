import json, re, collections
from pathlib import Path as P
def ids(x):return set(re.findall(r'\b(?:GSM[0-9]+|PRJ[A-Z]+[0-9]+|SRR[0-9]+|SRX[0-9]+|SAM[NED][A-Z]?[0-9]+)\b',x))
def history():
 files={};prior=collections.defaultdict(set);samples=set();seen=collections.defaultdict(set)
 for d in P('..').glob('Panel*'):
    if not d.is_dir() or d.resolve()==P.cwd():continue
    for fp in (d/'geo').glob('*'):
        if not fp.is_file():continue
        m=re.match('(?:[SICM]|GSE)([0-9]{4,7})(?:_|[.])',fp.name)
        if m:prior[m[1]].add(d.name[-3:]+':'+fp.name[:1])
        if fp.suffix in ('.txt','.soft','.tsv') and fp.stat().st_size<70000000:samples.update(ids(fp.read_text(encoding='utf8',errors='ignore')))
    for f in d.glob('*.jsonl'):
        for l in f.open(encoding='utf8',errors='ignore'):
            try:r=json.loads(l);e=r['accession'][3:];n=int(r['n_samples'])
            except:continue
            if e.isdigit() and n>=216:
                seen[e].add(f.name)
                r.pop('samples',None);files[e]=r
    for f in [*d.glob('*.py'),*d.glob('*.md'),*d.glob('*.R')]:
        if f.stat().st_size>2000000:continue
        for e in re.findall(r'(?i)\bGSE(\d{4,7})\b',f.read_text(encoding='utf8',errors='ignore')):prior[e].add(d.name[-3:]+':ref')
 for k,v in [('mentioned',seen),('prior',prior)]:P('screen/'+k+'.json').write_text(json.dumps({a:sorted(b) for a,b in sorted(v.items())},indent=1))
 P('screen/historicalIDs.txt').write_text('\n'.join(sorted(samples)))
 P('screen/history.json').write_text(json.dumps(files))
 print(len(prior),len(seen),len(samples),collections.Counter(re.match('[A-Z]+',t)[0] for t in samples))
if __name__=='__main__':history()
