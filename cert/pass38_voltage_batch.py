"""Shard the exact abelian voltage producer; run from checks/."""
import argparse, json
from pathlib import Path
from pass38_voltage_independent import involutions, canonical, build, hnf, search
from pass38_verify_voltage_ind import verify

def solve(P, inv, cap):
    r, adj, rels = build(P, inv)
    root = hnf(r, rels)
    todo, done = [root], {}
    while todo:
        H = todo.pop()
        if H in done: continue
        if len(done) >= cap: raise RuntimeError('state cap; incomplete quotient')
        L, path = search(r, adj, H)
        children = set()
        if isinstance(L, int):
            for i, (a,z) in enumerate(path):
                for b,w in path[:i]:
                    if a == b:
                        K = hnf(r,H+(tuple(x-y for x,y in zip(z,w)),))
                        assert K != H
                        children.add(K)
            todo.extend(sorted(children,reverse=True))
        done[H] = dict(H=H,L=L,path=path,children=sorted(children))
    return dict(inv=inv,r=r,root=root,states=list(done.values()))

def main():
    p=argparse.ArgumentParser();p.add_argument('P',type=int);p.add_argument('--shards',type=int,default=1);p.add_argument('--shard',type=int,default=0);p.add_argument('--merge',action='store_true');p.add_argument('--cap',type=int,default=5000);p.add_argument('--prefix',default='pass38_voltage_ind_cert');a=p.parse_args()
    assert a.P>=1 and 0<=a.shard<a.shards
    def file(i):return Path(f'{a.prefix}_P{a.P}_shard{i}of{a.shards}.jsonl')
    if a.merge:
        rows=[json.loads(line) for i in range(a.shards) for line in file(i).read_text().splitlines()]
        print('VERIFIED',a.P,verify(a.P,rows),flush=True)
        Path(f'{a.prefix}_P{a.P}.json').write_text(json.dumps(rows,separators=(',',':')))
        return
    with file(a.shard).open('w') as f:
        for j,inv in enumerate(i for i in involutions(a.P) if canonical(a.P,i)):
            if j%a.shards!=a.shard:continue
            row=solve(a.P,inv,a.cap);f.write(json.dumps(row,separators=(',',':'))+'\n');f.flush()
            print(j,inv,len(row['states']),flush=True)
if __name__=='__main__':main()
