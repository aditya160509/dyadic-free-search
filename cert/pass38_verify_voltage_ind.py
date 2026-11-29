"""Independent proof checker: no graph search. Check quotient certificates via integer arithmetic.
Requires SymPy only for the exact column lattice HNF of an enlarged relation lattice.
"""
import json,sys
from pathlib import Path
from itertools import combinations
from collections import Counter
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form

def tup(x):return tuple(tup(y) if isinstance(y,list) else y for y in x)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def pivot(c):return max(i for i,v in enumerate(c) if v)
def member(x,H):
    x=list(x)
    for c in reversed(H):
        p=pivot(c);q,r=divmod(x[p],c[p]);
        if r:return False
        x=[a-q*b for a,b in zip(x,c)]
    return not any(x)
def hnf(r,H):
    if not H:return ()
    A=hermite_normal_form(Matrix(r,len(H),lambda i,j:H[j][i]));return tuple(tuple(int(A[i,j]) for i in range(r)) for j in range(A.cols))
def involution_maps(P):
    # Independent enumeration by smallest unmatched vertex and self-pairs.
    p=[-1]*P
    def dfs():
        if -1 not in p:yield tuple(p);return
        a=p.index(-1)
        for b in range(a,P):
            if p[b]!=-1:continue
            p[a]=b;p[b]=a;yield from dfs();p[a]=p[b]=-1
    yield from dfs()
def orbit(p):
    P=len(p)
    return {tuple((e*p[(e*(i-k))%P]+k)%P for i in range(P)) for e in (-1,1) for k in range(P)}
def verify(P,rows):
    actual=set(involution_maps(P));covered=set();stats=Counter();number=0
    for row in rows:
        inv=tup(row['inv']);p=[-1]*P
        for a,b in inv:
            assert 0<=a<=b<P and p[a]==p[b]==-1;p[a]=b;p[b]=a
        assert -1 not in p
        orb=orbit(p);assert not (orb&covered);covered|=orb
        pairs=[(a,b) for a,b in inv if a<b];fixed=[a for a,b in inv if a==b]
        r=1+len(pairs)+len(fixed);assert row['r']==r
        zero=(0,)*r
        def unit(j,k):return tuple(k if i==j else 0 for i in range(r))
        expected_root=tuple(unit(j,2) for j in range(1+len(pairs),r))
        root=tup(row['root']);assert root==expected_root
        # Construct voltage arcs independently, including all rim and reverse edges.
        adj={i:[((i+1)%P,unit(0,1) if i==P-1 else zero),((i-1)%P,unit(0,-1) if i==0 else zero)] for i in range(P)}
        for j,(a,b) in enumerate(pairs,1):adj[a].append((b,unit(j,1)));adj[b].append((a,unit(j,-1)))
        for j,a in enumerate(fixed,1+len(pairs)):adj[a].append((a,unit(j,1)))
        states={tup(s['H']):s for s in row['states']};assert len(states)==len(row['states']);assert root in states
        reached=set();stack=[root]
        while stack:
            H=stack.pop()
            if H in reached:continue
            reached.add(H);s=states[H];L=s['L'];stats[str(L)]+=1
            assert all(len(c)==r and any(c) and c[pivot(c)]>0 for c in H)
            assert list(map(pivot,H))==sorted(set(map(pivot,H)))
            assert hnf(r,H)==H
            assert all(member(c,H) for c in root)
            children=tup(s['children']);assert len(set(children))==len(children)
            if L=='INVALID':
                assert not children and s['path'] is None
                assert any(any(b==a and member(v,H) for b,v in edges) or any(b==d and member(sub(v,w),H) for (b,v),(d,w) in combinations(edges,2)) for a,edges in adj.items())
                continue
            assert L in (4,8,16,32,64)
            C=tup(s['path']);assert len(C)==L
            for a,v in C:assert 0<=a<P and len(v)==r
            collision_diffs=[]
            for (a,v),(b,w) in combinations(C,2):
                if a==b:
                    d=sub(v,w);assert not member(d,H);collision_diffs.append(d)
            for (a,v),(b,w) in zip(C,C[1:]+C[:1]):assert any(b==d and member(sub(sub(w,v),u),H) for d,u in adj[a])
            expected={hnf(r,H+(d,)) for d in collision_diffs}
            assert set(children)==expected and H not in expected
            for child in children:assert child in states and all(member(c,child) for c in H)
            stack.extend(children)
        assert reached==set(states);number+=len(reached)
    assert covered==actual
    return len(rows),len(actual),number,dict(stats)

def main():
    for P in map(int,sys.argv[1:]):
        rows=json.loads(Path(f'pass38_voltage_ind_cert_P{P}.json').read_text());stat=verify(P,rows);print('VERIFIED',P,stat,flush=True)
        if P==3:
            # Negative controls: corrupt a cycle and remove a collision child.
            import copy
            a=copy.deepcopy(rows);s=next(s for row in a for s in row['states'] if isinstance(s['L'],int));s['path'][1]=s['path'][0]
            try:verify(P,a)
            except AssertionError:print('negative control duplicate vertex rejected')
            else:raise AssertionError('corrupt cycle accepted')
            a=copy.deepcopy(rows);s=next(s for row in a for s in row['states'] if s['children']);s['children'].pop()
            try:verify(P,a)
            except AssertionError:print('negative control missing child rejected')
            else:raise AssertionError('missing child accepted')
if __name__=='__main__':main()
