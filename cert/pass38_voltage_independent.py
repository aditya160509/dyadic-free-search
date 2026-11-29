"""Collision branching in the abelian cover of a residue diagram. Quick generic-case probe.
Each symbolic vertex is (residue, voltage vector). A fixed residue uses one common order-two generator.
"""
from functools import lru_cache
from itertools import permutations
from sympy import Matrix
from sympy.matrices.normalforms import hermite_normal_form
import sys, time

def involutions(P):
    def f(rest):
        if not rest: yield ();return
        a,*rs=rest
        for q in f(rs):yield ((a,a),)+q
        for b in rs:
            for q in f([x for x in rs if x!=b]):yield ((a,b),)+q
    yield from f(list(range(P)))

def canonical(P,inv):
    p=dict((a,b) for x,y in inv for a,b in ((x,y),(y,x)))
    tup=tuple(p[i] for i in range(P))
    for e in (1,-1):
        for k in range(P):
            q=tuple((e*p[(e*(i-k))%P]+k)%P for i in range(P))
            if q<tup:return False
    return True

def build(P,inv):
    pairs=[(a,b) for a,b in inv if a!=b];fixed=[a for a,b in inv if a==b];r=1+len(pairs)+len(fixed)
    zero=(0,)*r
    def unit(j,k=1):return tuple(k if i==j else 0 for i in range(r))
    adj=[[] for _ in range(P)]
    for i in range(P):
        adj[i].append(((i+1)%P,unit(0) if i==P-1 else zero));adj[i].append(((i-1)%P,unit(0,-1) if i==0 else zero))
    for j,(a,b) in enumerate(pairs,1):adj[a].append((b,unit(j)));adj[b].append((a,unit(j,-1)))
    for a,b in inv:
        if a==b:adj[a].append((a,unit(1+len(pairs)+fixed.index(a))))
    return r,adj,tuple(unit(j,2) for j in range(1+len(pairs),r))

def hnf(r,rels):
    if not rels:return ()
    H=hermite_normal_form(Matrix(r,len(rels),lambda i,j:rels[j][i]));return tuple(tuple(int(H[i,j]) for i in range(r)) for j in range(H.cols))

def search(r,adj,H,limit=32):
    zero=(0,)*r
    piv=[(max(i for i,x in enumerate(c) if x),c) for c in H][::-1]
    @lru_cache(None)
    def normal(v):
        v=list(v)
        for i,c in piv:
            q=v[i]//c[i]
            if q:v=[a-q*b for a,b in zip(v,c)]
        return tuple(v)
    @lru_cache(None)
    def neighbors(v):
        a,z=v;return tuple((b,normal(tuple(x+y for x,y in zip(z,w)))) for b,w in adj[a])
    for a in range(len(adj)):
        v=(a,zero);ns=neighbors(v)
        if v in ns or len(set(ns))!=3:return 'INVALID',None
    for L in (4,8,16,32):
        if L>limit:break
        for a in range(len(adj)):
            start=(a,zero);path=[start];used={start}
            if L>=32:
                ends={}
                def meet(v):
                    if len(path)==L//2+1:
                        middle=set(path[1:-1])
                        for other in ends.get(v,()):
                            if middle.isdisjoint(other[1:-1]):return tuple(path)+tuple(reversed(other[1:-1]))
                        ends.setdefault(v,[]).append(tuple(path));return None
                    for w in neighbors(v):
                        if w in used:continue
                        used.add(w);path.append(w);res=meet(w)
                        if res:return res
                        path.pop();used.remove(w)
                    return None
                cycle=meet(start)
                if cycle:return L,cycle
                continue
            def dfs(v):
                if len(path)==L:return start in neighbors(v)
                for w in neighbors(v):
                    if w in used:continue
                    used.add(w);path.append(w)
                    if dfs(w):return True
                    path.pop();used.remove(w)
                return False
            if dfs(start):return L,tuple(path)
    return 'OPEN',None

def main():
    P=int(sys.argv[1]);start=time.monotonic();stat={}
    # Generic controls: K4 as quotient of rim/chords and no simple cycle of order 4 in a line.
    for inv in involutions(P):
        if not canonical(P,inv):continue
        r,adj,rels=build(P,inv);H=hnf(r,rels);v,c=search(r,adj,H)
        stat[v]=stat.get(v,0)+1
        print('P',P,'inv',inv,'generic',v,'witness',c,flush=True)
    print('SUMMARY',P,stat,'seconds',time.monotonic()-start)
if __name__=='__main__':main()
