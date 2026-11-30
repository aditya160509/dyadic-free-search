import sys,itertools
def parse(g6):
    d=[ord(c)-63 for c in g6]; n=d[0]; bits=[]
    for x in d[1:]: bits+=[(x>>k)&1 for k in range(5,-1,-1)]
    E=[];k=0
    for j in range(1,n):
        for i in range(j):
            if bits[k]: E.append((i,j))
            k+=1
    return n,E
if __name__=="__main__":
  for g in sys.argv[1:]:
    n,E=parse(g); adj={v:set() for v in range(n)}
    for a,b in E: adj[a].add(b); adj[b].add(a)
    ports=[v for v in adj if len(adj[v])==2]
    tri=[t for t in itertools.combinations(range(n),3) if all(b in adj[a] for a,b in itertools.combinations(t,2))]
    print(g,'n',n,'ports',ports,'triangles',tri)
    print(' adj',{v:sorted(adj[v]) for v in adj})
