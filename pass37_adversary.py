"""Adversarial local search: C4/C8-free Hamiltonian cubic chord diagrams minimising the number of
dyadic lengths reachable by Engine A (arc swaps) and, with mode a1, Engine A1 (one crossing pair).
usage: n seed steps [a1]. On reaching score (0,0) the full graph is searched for 16- and 32-cycles.
Score 0 = Engine A alone finds no power-of-two cycle. usage: n seed steps"""
import sys, random
def engineA(n,p):
    allm=0
    for c in range(n):
        F=[1]+[0]*n
        for j in range(n):
            v=(c+1+j)%n; a=(p[v]-c-1)%n
            F[j+1]=F[j]|(F[a]<<(j-a-1) if a<j else 0)
        allm|=F[n]
    return [L for L in (4,8,16,32,64,128,256,512,1024) if L<=n and allm>>(n-L)&1]
def engines(n,p,powers):
    allA=0
    for c in range(n):
        F=[1]+[0]*n
        for j in range(n):
            a=(p[(c+1+j)%n]-c-1)%n
            F[j+1]=F[j]|(F[a]<<(j-a-1) if a<j else 0)
        allA|=F[n]
    A={L for L in powers if allA>>(n-L)&1}
    P=[[0]*n for _ in range(n)]
    for u in range(n):
        P[u][0]=1
        for k in range(1,n):
            kx=(p[(u+k)%n]-u)%n
            P[u][k]=P[u][k-1]<<1 | (P[u][kx]<<1 if 0<kx<k else 0)
    mask=(1<<(max(powers)+1))-1
    def sumset(X,Y):
        r=0; i=0
        while X:
            if X&1: r|=(Y<<i)&mask
            X>>=1; i+=1
            if i>max(powers): break
        return r
    all1=0
    for a in range(n):
        c=p[a]; kc=(c-a)%n
        for kb in range(1,kc):
            b=(a+kb)%n; kd=(p[b]-a)%n
            if kd<=kc: continue
            all1|=sumset(P[a][kb]&mask,P[c][kd-kc]&mask)<<2
            all1|=sumset(P[b][kc-kb]&mask,P[p[b]][n-kd]&mask)<<2
    return sorted(A), sorted(L for L in powers if all1>>L&1)
def nbrs(n,p,v): return ((v+1)%n,(v-1)%n,p[v])
def has_short(n,p,verts):
    # any cycle of length 4 or 8 through a vertex in verts
    for s in verts:
        stack=[(s,[s])]
        while stack:
            v,path=stack.pop()
            for w in nbrs(n,p,v):
                if w==s and len(path) in (4,8): return True
                if w not in path and len(path)<8: stack.append((w,path+[w]))
    return False
def nshort(n,p):
    return sum(has_short(n,p,(v,)) for v in range(n))
def ok(n,p):
    return all(p[i] not in ((i+1)%n,(i-1)%n) for i in range(n)) and not has_short(n,p,range(n))
n,seed,steps=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3])
rng=random.Random(seed)
v=list(range(n)); rng.shuffle(v); p=[0]*n
for i in range(0,n,2): p[v[i]]=v[i+1]; p[v[i+1]]=v[i]
MODE=sys.argv[4] if len(sys.argv)>4 else 'a'
POW=[L for L in (4,8,16,32,64,128,256) if L<n]
def dy(p):
    if MODE=='a': return engineA(n,p)
    A,A1=engines(n,p,POW); return sorted(set(A)|set(A1))
def score(p): return (sum(p[i] in ((i+1)%n,(i-1)%n) for i in range(n))+nshort(n,p), len(dy(p)))
def has_len(p,L):
    for s0 in range(n):
        stack=[(s0,[s0])]
        while stack:
            v,path=stack.pop()
            for w in nbrs(n,p,v):
                if w==s0 and len(path)==L: return True
                if w>s0 and w not in path and len(path)<L: stack.append((w,path+[w]))
    return False
best=score(p)
for t in range(steps):
    if t%500==0: print('step',t,'score (bad vertices, dyadic count)',best,flush=True)
    a=rng.randrange(n); c=rng.randrange(n); b,d=p[a],p[c]
    if len({a,b,c,d})<4 or c==b: continue
    q=p[:]
    if rng.random()<.5: q[a],q[c],q[b],q[d]=c,a,d,b
    else: q[a],q[d],q[b],q[c]=d,a,c,b
    s=score(q)
    if s<=best: p,best=q,s
    if best==(0,0): break
print('n',n,'seed',seed,'mode',MODE,'steps',t+1,'score',best,'dyadic',dy(p),'matching',p,flush=True)
if best==(0,0): print('FULL GRAPH: has 16-cycle',has_len(p,16) if n>16 else None,'has 32-cycle',has_len(p,32) if n>32 else None,flush=True)
