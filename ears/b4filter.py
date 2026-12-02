# Keep graphs shaped like B4: min degree 3, at least one vertex of degree >= 4, high vertices independent, every neighbour of a high vertex cubic.
import sys
def parse(s):
    n=ord(s[0])-63; adj=[set() for _ in range(n)]; k=0
    for j in range(1,n):
        for i in range(j):
            if (ord(s[1+k//6])-63)>>(5-k%6)&1: adj[i].add(j); adj[j].add(i)
            k+=1
    return adj
for line in sys.stdin:
    s=line.strip()
    if not s: continue
    a=parse(s); H=[v for v in range(len(a)) if len(a[v])>=4]
    if H and all(len(a[u])==3 for v in H for u in a[v]): print(s)
