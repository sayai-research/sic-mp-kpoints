import csv,gzip,re,hashlib,sys,json
from pathlib import Path
base=Path(__file__).resolve().parent
results={}
for name,md5 in [('52080797','7eb0c49fc169ba92783f2f6d0d19d741'),('64706751','1555268d3aa59d20262cb9d01ce0994b'),('71653870','e63906af07b0408ee3eaa7028aa02d27')]:
 p=Path(sys.argv[1])/(name+'.gz')
 assert hashlib.md5(p.read_bytes(),usedforsecurity=False).hexdigest()==md5
 rows=[];ids=0
 with gzip.open(p,'rt') as f:
  for n,r in enumerate(csv.DictReader(f),1):
   ids+=int('mp-624397' in str(r))
   pairs=re.findall(r'([A-Z][a-z]*)([0-9.]*)',r['formula'])
   if set(k for k,v in pairs)!={'C','Si'}:continue
   counts=[sum(float(v or 1) for k,v in pairs if k==s) for s in ['C','Si']]
   if counts[0]==counts[1]:rows.append(r)
 print(name,n,len(rows),ids)
 results[name]=dict(md5=md5,rows=n,id_matches=ids,SiC=rows)
json.dump(results,open(base/'benchmark.json','w'),indent=1)
