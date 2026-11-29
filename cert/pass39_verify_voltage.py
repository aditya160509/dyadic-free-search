"""Independent verifier (pass 39, written separately from Astra's pass38 code) for the collision
certificates of Theorem 38.1: every cycle-and-matching abelian voltage model on P <= 10 residues
has a simple cycle of length 4, 8, 16 or 32.

Uses only: the certificate's involution list and, per state, its claimed witness path. Everything
else is recomputed here: the root lattice, canonical forms (own Hermite normal form), adjacency,
distinctness, INVALID claims, and the full set of collision children (the certificate's own child
lists are ignored). Every involution of the P residues must be dihedrally equivalent to a
certified one.

Model (coordinates of Z^r): index 0 = rim wrap x; then one coordinate per matched pair i<j, in
the order the pairs appear in the certificate's involution list; then one per fixed residue, in
order. Edges: (i,z)-(i+1,z) for i<P-1, (P-1,z)-(0,z+e0); pair i<j: (i,z)-(j,z+e_pair);
fixed i: (i,z)-(i,z+e_f) with 2e_f in the root lattice.
usage: python3 pass39_verify_voltage.py P [P ...]"""
import json, sys, itertools
from pathlib import Path

def hnf(rows, r):
    """Row Hermite normal form over Z: pivots positive, entries above a pivot reduced to [0,pivot)."""
    M = [list(v) for v in rows if any(v)]
    out, col = [], 0
    while M and col < r:
        M = [v for v in M if any(v)]
        nz = [v for v in M if v[col] != 0]
        if not nz:
            col += 1; continue
        while len(nz) > 1:                       # Euclid on column col
            nz.sort(key=lambda v: abs(v[col]))
            piv = nz[0]
            for v in nz[1:]:
                q = v[col] // piv[col]
                for k in range(r): v[k] -= q * piv[k]
            nz = [v for v in nz if v[col] != 0]
        piv = nz[0]
        if piv[col] < 0: piv[:] = [-x for x in piv]
        out.append(piv); M = [v for v in M if v is not piv and any(v)]
        col += 1
    # reduce entries above pivots
    for a in range(len(out)):
        pc = next(k for k in range(r) if out[a][k])
        for b in range(a):
            q = out[b][pc] // out[a][pc]
            for k in range(r): out[b][k] -= q * out[a][k]
    return tuple(tuple(v) for v in out)

def reduce(v, H):
    v = list(v)
    for row in H:
        pc = next(k for k in range(len(row)) if row[k])
        q = v[pc] // row[pc]
        for k in range(len(v)): v[k] -= q * row[k]
    return tuple(v)

def member(v, H): return not any(reduce(v, H))

def model(P, inv):
    pairs = [(a, b) for a, b in inv if a != b]
    fixed = [a for a, b in inv if a == b]
    r = 1 + len(pairs) + len(fixed)
    def e(k): return tuple(int(t == k) for t in range(r))
    chord = {}
    for idx, (a, b) in enumerate(pairs):
        i, j = min(a, b), max(a, b)
        chord[i] = (j, e(1 + idx)); chord[j] = (i, tuple(-x for x in e(1 + idx)))
    for idx, a in enumerate(fixed):
        chord[a] = (a, e(1 + len(pairs) + idx))
    root = [tuple(2 * x for x in e(1 + len(pairs) + idx)) for idx in range(len(fixed))]
    def add(z, w): return tuple(x + y for x, y in zip(z, w))
    def nbrs(i, z):
        fwd = (i + 1, z) if i < P - 1 else (0, add(z, e(0)))
        bwd = (i - 1, z) if i > 0 else (P - 1, add(z, tuple(-x for x in e(0))))
        j, w = chord[i]
        return [fwd, bwd, (j, add(z, w))]
    return r, root, nbrs

def same(u, v, H): return u[0] == v[0] and member(tuple(x - y for x, y in zip(u[1], v[1])), H)

def verify_type(P, entry):
    inv = [tuple(x) for x in entry['inv']]
    r, root, nbrs = model(P, inv)
    assert entry['r'] == r, ('r mismatch', inv)
    states = {hnf(s['H'], r): s for s in entry['states']}
    R = hnf(root, r)
    assert R in states, ('root state missing', inv)
    seen, todo, kinds = set(), [R], {}
    while todo:
        H = todo.pop()
        if H in seen: continue
        seen.add(H); s = states[H]; z0 = (0,) * r
        if s['L'] == 'INVALID':
            ok = False
            for i in range(P):
                N = nbrs(i, z0)
                if any(same(x, (i, z0), H) for x in N) or any(same(N[a], N[b], H) for a, b in ((0, 1), (0, 2), (1, 2))):
                    ok = True
            assert ok, ('INVALID claim false', inv, H)
            kinds['INVALID'] = kinds.get('INVALID', 0) + 1
            continue
        L = s['L']; path = [(v[0], tuple(v[1])) for v in s['path']]
        assert L in (4, 8, 16, 32) and len(path) == L, ('bad length', inv, H)
        for a in range(L):
            u, v = path[a], path[(a + 1) % L]
            assert any(same(v, w, H) for w in nbrs(*u)), ('not adjacent', inv, H, a)
        for a, b in itertools.combinations(range(L), 2):
            assert not same(path[a], path[b], H), ('repeated vertex', inv, H)
        for a, b in itertools.combinations(range(L), 2):     # every possible collision
            if path[a][0] != path[b][0]: continue
            d = tuple(x - y for x, y in zip(path[a][1], path[b][1]))
            C = hnf(list(H) + [d], r)
            assert C in states, ('collision child missing', inv, H, d)
            todo.append(C)
        kinds[L] = kinds.get(L, 0) + 1
    return inv, len(seen), kinds

def dihedral_orbit(P, inv):
    m = {}
    for a, b in inv: m[a] = b; m[b] = a
    out = set()
    for k in range(P):
        for refl in (False, True):
            f = (lambda i: (-i + k) % P) if refl else (lambda i: (i + k) % P)
            out.add(tuple(sorted({tuple(sorted((f(a), f(m[a])))) for a in range(P)})))
    return out

def all_involutions(P):
    def go(rest):
        if not rest: yield []; return
        a = rest[0]
        for r in go(rest[1:]): yield [(a, a)] + r
        for b in rest[1:]:
            for r in go([x for x in rest[1:] if x != b]): yield [(a, b)] + r
    for inv in go(list(range(P))): yield tuple(sorted(inv))

if __name__ == '__main__':
    here = Path(__file__).parent
    for P in map(int, sys.argv[1:]):
        cert = json.load(open(here / f'pass38_voltage_ind_cert_P{P}.json'))
        certified = set(); total = 0; agg = {}
        for entry in cert:
            inv, n, kinds = verify_type(P, entry)
            certified.add(tuple(sorted(tuple(sorted(x)) for x in inv))); total += n
            for k, v in kinds.items(): agg[k] = agg.get(k, 0) + v
        invs = list(all_involutions(P))
        missing = [i for i in invs if not (dihedral_orbit(P, i) & certified)]
        assert not missing, ('involution not covered', missing[:3])
        print(f'P={P}: VERIFIED independently; {len(cert)} types, {len(invs)} involutions covered, '
              f'{total} reachable states, kinds {dict(sorted(agg.items(), key=str))}', flush=True)
