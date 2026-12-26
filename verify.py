"""Offline verification, Python 3.9+. No QE or MLIP installation required."""
import csv, json, re, math, sys, statistics, hashlib
from pathlib import Path
ROOT=Path(__file__).resolve().parent
def check(ok,msg):
    if not ok: raise ValueError(msg)
def read(name):
    with (ROOT/name).open(encoding='utf8') as f: return list(csv.DictReader(f))
def save(name,rows):
    file=ROOT/'results'/name
    if '--write' in sys.argv:
        with file.open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=rows[0].keys())
            w.writeheader()
            w.writerows(rows)
    stored=read(file)
    check(len(rows)==len(stored),name)
    for a,b in zip(rows,stored):
        for k,v in a.items():
            check(abs(v-float(b[k]))<1e-7 if isinstance(v,float) else str(v)==b[k],(name,k,v,b[k]))
def energy(file,n,s):
    e=re.findall(r'!\s+total energy\s*=\s*([-+.0-9Ee]+)\s*Ry',s)
    check(len(e)==1 and 'JOB DONE.' in s and 'convergence has been achieved' in s and
          re.search(r'number of atoms/cell\s*=\s*'+str(n)+r'\b',s),file)
    return float(e[0])*13605.693122994/n
def D(t,a,b,w=9/11):
    return (t-a)-w*(b-a)
def main():
    for line in (ROOT/'inputs.sha256').read_text().splitlines():
        h,path=line.split(maxsplit=1)
        check(hashlib.sha256((ROOT/path).read_bytes()).hexdigest()==h,path)
    mp={r['MP_ID']:r for r in read('data/mp27.csv')}
    lo={r['MP_ID']:r for r in read('data/SiC_Loew19.csv')}
    check(len(mp)==27 and len(lo)==19 and 'mp-624397' not in lo,'entry counts')
    check(mp['mp-624397']['N_atoms']=='22' and mp['mp-570804']['N_atoms']=='26','polytypes')
    def E(k):return 1000*float(mp[k]['MP_eV_atom'])
    a,b,t,u,c=map(E,['mp-11714','mp-7631','mp-624397','mp-11713','mp-8062'])
    diffs=[]
    for k,r in lo.items():
        check(mp[k]['GGA_task']==r['task'] and abs(E(k)-1000*float(r['MP_eV_atom']))<1e-7,k)
        v=E(k)-a-1000*(float(r['Loew_eV_atom'])-float(lo['mp-11714']['Loew_eV_atom']))
        check(abs(v-float(r['MP_minus_Loew_vs4H_meV_atom']))<1e-7,k)
        if r['MP_grid'].startswith('9x9x') and k!='mp-11714':diffs.append(abs(v))
    check(len(diffs)==12 and round(statistics.median(diffs),2)==.16,'Loew median')
    print('MP 27 / Loew 19 verified. MP D(33R), D(15R):',D(t,a,b),D(u,a,b,.6))
    rec,static=json.loads((ROOT/'data/records.json').read_text())
    xyz=(ROOT/'data/mp-624397.extxyz').read_text().splitlines()
    check('frame_id=mp-624397-0-2 ' in xyz[1] and float(re.search(r' energy=(\S+)',xyz[1])[1])==rec['E'],'frame')
    check(int(xyz[0])==len(rec['structure']['sites'])==22 and static['task']==1774589,'tasks')
    for l,site in zip(xyz[2:24],rec['structure']['sites']):
        check(max(abs(float(x)-y) for x,y in zip(l.split()[1:4],site['xyz']))<1e-7,'coordinates')
    bench=json.loads((ROOT/'data/benchmark.json').read_text())
    check(all(bench[k]['SiC']==[] for k in ['64706751','71653870']),'WBM')
    def corr(s,i):return sum(1 if v==s[(j+i)%len(s)] else -1 for j,v in enumerate(s))/len(s)
    for i in range(1,6):
        check(math.isclose(corr('++---+++---',i),(2*corr('++--',i)+9*corr('+++---',i))/11)==(i<5),'correlations')
    raw=[];measures=[];models=[];summary=[]
    for platform in ['Linux','Mac']:
        q={}
        chunks=(ROOT/'qe'/(platform.lower()+'.txt')).read_text().split('### ')[1:]
        logs=dict(c.split('\n',1) for c in chunks)
        check(len(chunks)==len(logs)==14,platform)
        for f in sorted((ROOT/'qe/inputs').glob('*.in')):
            k=f.stem
            n=int(re.search(r'nat\s*=\s*(\d+)',f.read_text())[1])
            q[k]=energy(k,n,logs[k])
            raw.append(dict(platform=platform,job=k,atoms=n,grid=f.read_text().strip().splitlines()[-1],meV_atom=q[k]))
        for k,r,w in [('coarse',9,9/11),('match',9,9/11),('fine',12,9/11),('mp06',9,.6),('h5k9',9,.6),('h5k12',12,.6)]:
            measures.append(dict(platform=platform,job=k,D_meV_atom=D(q[k],q['h4k'+str(r)],q['h6k'+str(r)],w)))
        print(platform,'33R and 15R D:',*[round(i['D_meV_atom'],6) for i in measures[-6:]])
        print('15R axial, in-plane changes:',q['ax08']-q['mp04'],q['ab08']-q['mp04'])
        q3=q['fine']-q['c3hex']
        check(abs(q3+.4199809475976508)<1e-6,'3C QE')
        predictions={}
        for row in read('data/model_inputs.csv'):
            if row['platform']!=platform:continue
            y,z,x=[1000*float(row['E'+k+'_eV_atom']) for k in ('4H','6H','33R')]
            predictions[row['model']]=[D(x,y,z),x-y,float(row['E33R_minus_E3C_meV_atom'])]
        check(set(predictions)=={'mace','chgnet','sevenn','omat'},'model list')
        for i,(label,P,Q) in enumerate([('D',D(t,a,b),measures[-4]['D_meV_atom']),('33R-4H',t-a,q['fine']-q['h4k12']),('33R-3C',t-c,q3)]):
            vals=[]
            for m,v in predictions.items():
                x=v[i];vals.append(x)
                models.append(dict(platform=platform,metric=label,model=m,prediction=x,MP=P,QE=Q,abs_MP=abs(x-P),abs_QE=abs(x-Q)))
            A=abs(P-Q);B=max(vals)-min(vals)
            summary.append(dict(platform=platform,metric=label,A=A,B=B,max_abs_QE=max(abs(x-Q) for x in vals),R=A/B))
            print(label,'A %.6f B %.6f max error %.6f R %.2f'%(A,B,summary[-1]['max_abs_QE'],A/B))
    for fname,table in [('qe_energies.csv',raw),('qe_contrasts.csv',measures),('mlip_results.csv',models),('summary.csv',summary)]:
        save(fname,table)
    print('PASS: all checks completed')
if __name__=='__main__':main()
