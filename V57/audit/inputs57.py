"""Check both locked input lists directly against files without executing production scripts."""
import check57 as ck
from hashlib import file_digest
import json
if not __debug__:raise RuntimeError('Assertions required')
archive={'parameters.csv':ck.V55/'results','weights.csv':ck.V55/'plan',
         'frozen_source.npz':ck.V55/'base52/payload','model.py':ck.V55/'code',
         'project.py':ck.V55/'code','decision.py':ck.V56,'analysis56.py':ck.V56}
report={}
for lock,n in [('plan',39),('external',26)]:
    manifest=ck.rows(ck.ROOT/lock/'inputs.csv')
    seen=set()
    for row in manifest:
        e,f=row['study'],row['file']
        if e=='archive':src=archive[f]
        elif e=='shared':src=ck.ROOT
        elif lock=='plan':
            base=ck.V54 if e in ck.PREV[:3] else ck.V55
            src=base if f.endswith('.txt') else base/'geo54/inputs'
        else:src=ck.ROOT/('private/new' if f.endswith('.txt') else 'frozen_importers/inputs')
        with (src/f).open('rb') as h: actual=file_digest(h,'sha256').hexdigest()
        assert actual==row['digest'],(lock,e,f,actual)
        assert (e,f) not in seen
        seen.add((e,f))
    assert len(seen)==n
    report[lock]=len(seen)
print(json.dumps(report))
(ck.HERE/'inputs.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf8')
