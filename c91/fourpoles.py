#!/usr/bin/env python3
"""Audit labelled 4-poles from the pass86 enumerator (extended to p=4).
All ports distinct, vertices 0,1 on left and 2,3 on right. The
local no-small-cut condition is necessary for a block of a cyclically
4-edge-connected cubic graph with at least two vertices outside it.
"""
import collections, json, math, sys
from itertools import product
from pathlib import Path
import networkx as nx


def local_ok(a):
    n=len(a); e=bytearray(1<<n)
    for s in range(1,1<<n):
        b=s&-s; v=b.bit_length()-1; t=s^b
        e[s]=e[t]+(a[v]&t).bit_count()
        k=s.bit_count()
        if k>=2 and 3*k-2*e[s]<4:
            return False
    return True


def paths(a,s,t):
    stack=[(s,1<<s,0)]
    while stack:
        v,mask,d=stack.pop()
        if v==t:
            yield mask,d;continue
        m=a[v]&~mask
        while m:
            b=m&-m; m^=b
            stack.append((b.bit_length()-1,mask|b,d+1))


def through(a):
    vals=set()
    for y,z in [(2,3),(3,2)]:
        q=list(paths(a,1,z))
        for mask,d in paths(a,0,y):
            for mask2,d2 in q:
                if not mask&mask2: vals.add(d+d2)
    return sorted(vals)


def main():
    res={};bad=[]; examples=[]
    for name in sys.argv[1:]:
        n=int(Path(name).stem.split('poles')[-1]); counts=collections.Counter()
        for line in Path(name).read_text().splitlines():
            a=list(map(int,line.split()));counts['enumerated']+=1
            if len(a)!=n:raise ValueError(name)
            if not local_ok(a):continue
            counts['local_cut_ok']+=1
            s=through(a)
            if not s:counts['no_through']+=1; continue
            g=math.gcd(*(x-s[0] for x in s))
            counts[f'gcd_{g}']+=1
            if g not in [1,2]:
                data={'n':n,'adj':a,'through':s,'gcd':g}
                bad.append(data)
            if len(examples)<5:examples.append({'n':n,'adj':a,'through':s,'gcd':g})
        res[n]=dict(counts); print(n,dict(counts),flush=True)
    print(json.dumps({'counts':res,'bad_examples':bad[:30],'bad_total':len(bad),'examples':examples},indent=2))

if __name__=='__main__':main()
