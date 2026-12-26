import json,itertools,math
from pathlib import Path
p=Path(__file__).resolve().parent/'data'
a,b=(json.loads((p/f'{k}18377.json').read_text()) for k in ['mp','loew'])
def xyz(u,m):
    return [sum(t*y for t,y in zip(u,r)) for r in zip(*m)]
def mag(y):return math.sqrt(sum(x*x for x in y))
def sub(u,v):return [x-y for x,y in zip(u,v)]
def wrap(v):return [x-round(x) for x in v]
for c in [a,b]:
    m=c['cell'];print('a, c',mag(sub(m[0],m[1])),mag(xyz([1]*3,m)))
    assert len(c['sites'])==20
best=(1e9,)
for sign in [-1,1]:
 for perm in itertools.permutations(range(3)):
    f=[[sign*t['frac'][i] for i in perm] for t in b['sites']]
    for j,t in enumerate(b['sites']):
        if t['element']!=a['sites'][0]['element']:continue
        shift=sub(a['sites'][0]['frac'],f[j])
        used=set();diff=[]
        for r in a['sites']:
            ds=[(wrap(sub(sub(r['frac'],x),shift)),i) for i,x in enumerate(f) if b['sites'][i]['element']==r['element']]
            v,i=min(ds,key=lambda pair:mag(pair[0]))
            used.add(i);diff.append(v)
        if len(used)!=20:continue
        center=[sum(y)/20 for y in zip(*diff)]
        lengths=[mag(xyz(sub(v,center),a['cell'])) for v in diff]
        best=min(best,(max(lengths),mag(lengths)/math.sqrt(20),sign,perm))
print('max and RMS displacement (A), sign and permutation',best)
assert best[0]<0.15
