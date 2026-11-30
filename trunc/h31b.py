"""Claude: truncation recursion. In B (cubic) with truncated set S and deleted vertex x, every cycle C of B - x lifts to
cycles of lengths |C|+t..|C|+2t (t = |C∩S|); the pole is dyadic-free iff no such interval meets {4,8,16} (+ triangles of S).
Checks the rule on H7b (K4) and H15 (its base), then searches order-31 poles from base B16 = H15 + x."""
import itertools, numpy as np, sys
from h import parse
from h31 import adjof, add_x, contract_triangles
D=(4,8,16)
def cycles(n,a):
    out=[]
    def dfs(s,u,path,mask):
        for w in a[u]:
            if w==s and len(path)>=3: out.append((mask,len(path)))
            elif w>s and not mask>>w&1: dfs(s,w,path+[w],mask|1<<w)
    for s in range(n): dfs(s,s,[s],1<<s)
    return out   # each cycle twice (two directions); fine
def forbidden(l,t): return any(l+t<=p<=l+2*t for p in D)
def popc(x):
    x=x-((x>>1)&0x55555555); x=(x&0x33333333)+((x>>2)&0x33333333); x=(x+(x>>4))&0x0F0F0F0F; return ((x*0x01010101)&0xFFFFFFFF)>>24
def search(n,E,k,report=True):
    a=adjof(n,E); C=cycles(n,a); hits=[]
    for x in range(n):
        cs=[(m,l) for m,l in C if not m>>x&1]
        masks=np.array([m for m,_ in cs],dtype=np.int64); lens=np.array([l for _,l in cs])
        others=[v for v in range(n) if v!=x]
        Ss=np.array([sum(1<<v for v in S) for S in itertools.combinations(others,k)],dtype=np.int64)
        for i in range(0,len(Ss),512):
            blk=Ss[i:i+512]
            T=popc(blk[:,None]&masks[None,:])
            bad=np.zeros(T.shape,bool)
            for p in D: bad|=(lens[None,:]+T<=p)&(p<=lens[None,:]+2*T)
            ok=~bad.any(1)
            for s in blk[ok]: hits.append((x,int(s)))
    return hits
if __name__=='__main__':
    # check rule: K4, truncate 2 -> H7b should appear
    K4=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]
    print('K4,k=2 hits:',len(search(4,K4,2)))
    n,E=parse('N?AA@AODAOP_KGGoGH?'); a=adjof(n,E); ports=[v for v in range(n) if len(a[v])==2]
    N,EX=add_x(n,E,ports); bn,BE,T=contract_triangles(N,EX)
    print('B8 (H15 base),k=4 hits:',len(search(bn,BE,4)))
    # H31 search: base B16 = H15 + x
    h=search(N,EX,8); print('B16 = H15+x, k=8 hits:',len(h), h[:5])
