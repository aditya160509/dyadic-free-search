"""Claude: test the gadget-recursion idea. Contract triangles of H7/H15 (+ the port vertex x) to see the base cubic graph,
then build order-31 3-pole candidates: truncate 8 vertices of a 16-vertex cubic base, delete one vertex, check no C4/C8/C16."""
import itertools,sys
from h import parse
def add_x(n,E,ports): return n+1, E+[(p,n) for p in ports]
def adjof(n,E):
    a=[set() for _ in range(n)]
    for u,v in E: a[u].add(v); a[v].add(u)
    return a
def has_cycle(a,L,n):
    for s in range(n):
        st=[(s,[s])]
        def dfs(u,path,used):
            d=len(path)-1
            if d==L-1: return s in a[u]
            for w in a[u]:
                if w>s and w not in used:
                    used.add(w); path.append(w)
                    if dfs(w,path,used): return True
                    path.pop(); used.discard(w)
            return False
        if dfs(s,[s],{s}): return True
    return False
def dyadic_free(a,n): return all(not has_cycle(a,L,n) for L in (4,8,16) if L<=n)
def contract_triangles(n,E):
    a=adjof(n,E); tri=[t for t in itertools.combinations(range(n),3) if all(y in a[x] for x,y in itertools.combinations(t,2))]
    rep={v:v for v in range(n)}
    for t in tri:
        for v in t: rep[v]=t[0]
    BE=[(rep[u],rep[v]) for u,v in E if rep[u]!=rep[v]]
    vs=sorted(set(rep.values())); idx={v:i for i,v in enumerate(vs)}
    return len(vs),[(idx[u],idx[v]) for u,v in BE],{idx[t[0]] for t in tri}
def truncate(n,E,S):
    """replace each vertex in S by a triangle"""
    a=adjof(n,E); m=n; port={}; NE=[]
    for v in S:
        t=[m,m+1,m+2]; m+=3; NE+= [(t[0],t[1]),(t[1],t[2]),(t[0],t[2])]
        for i,w in enumerate(sorted(a[v])): port[(v,w)]=t[i]
    for u,v in E:
        NE.append((port.get((u,v),u),port.get((v,u),v)))
    # relabel removing truncated originals
    keep=[v for v in range(m) if v not in S]; idx={v:i for i,v in enumerate(keep)}
    return len(keep),[(idx[u],idx[v]) for u,v in NE]
def canon_key(n,E):
    a=adjof(n,E); return tuple(sorted(len(a[v]) for v in range(n))), len(E)
if __name__=='__main__':
    for g in ['FCptO','FCZTO','N?AA@AODAOP_KGGoGH?']:
        n,E=parse(g); a=adjof(n,E); ports=[v for v in range(n) if len(a[v])==2]
        N,EX=add_x(n,E,ports); bn,BE,T=contract_triangles(N,EX)
        print(g,'-> base on',bn,'vertices, truncated',sorted(T),'edges',sorted(tuple(sorted(e)) for e in BE))
