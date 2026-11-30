"""Claude: order-31 gadget search by truncation. For cubic bases of order bn (geng res/mod shard), truncate k vertices,
delete one other vertex; report every choice whose 31-vertex 3-pole has no C4/C8/C16 (interval rule, see h31b.py)."""
import subprocess,sys,time
from h import parse
from h31b import search
bn,k,res,mod=map(int,sys.argv[1:5])
gs=subprocess.run(['geng','-cq','-d3','-D3',str(bn),f'{res}/{mod}'],capture_output=True,text=True).stdout.split()
t=time.time(); hits=[]
for g in gs:
    n,E=parse(g)
    for x,s in search(n,E,k): hits.append(f'{g} delete={x} truncate_mask={s}')
print(f'base={bn} k={k} shard={res}/{mod} bases={len(gs)} hits={len(hits)} {round(time.time()-t)}s')
open(f'hits_{bn}_{res}.txt','w').write('\n'.join(hits))
