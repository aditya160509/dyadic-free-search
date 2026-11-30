"""Independent verifier for hunt.c certificates (run: pypy3 -I verify_hunt.py hits.txt).
Re-derives everything from the physical edge list and the cell sizes:
 1. simple, cubic;
 2. each cell has exactly 3 outgoing link endpoints (3 distinct ports, or one vertex for size 1);
 3. no cycle inside a cell has power-of-two length;
 4. for every cycle of the contracted base graph, the set of lifted lengths
    (sum of internal port-to-port path lengths + number of links) has no power of two;
 5. brute force on the physical graph: no cycle of length 4, 8 or 16.
"""
import sys, itertools, networkx as nx
def dyadic(L): return L >= 4 and L & (L - 1) == 0
for line in open(sys.argv[1]):
    if 'HIT' not in line: continue
    line = line[line.index('HIT'):]
    sizes = list(map(int, line.split('cells')[1].split('edges')[0].split()))
    E = [tuple(map(int, x.split('-'))) for x in line.split('edges')[1].split()]
    G = nx.Graph(E); n = G.number_of_nodes()
    assert len(E) == G.number_of_edges(), 'multi-edge'; assert all(d == 3 for _, d in G.degree()), 'not cubic'
    cell = {}; off = 0
    for c, h in enumerate(sizes):
        for x in range(off, off + h): cell[x] = c
        off += h
    assert off == n
    links = [(a, b) for a, b in E if cell[a] != cell[b]]
    ok = True
    ports = {c: [] for c in range(len(sizes))}
    for a, b in links: ports[cell[a]].append(a); ports[cell[b]].append(b)
    for c in ports: assert len(ports[c]) == 3, 'cell without 3 links'
    T = {}
    for c, h in enumerate(sizes):
        H = G.subgraph([x for x in cell if cell[x] == c]).copy()
        if any(dyadic(len(cy)) for cy in nx.simple_cycles(H)): ok = False; print('internal dyadic in cell', c)
        for i, j in itertools.permutations(range(3), 2):
            p, q = ports[c][i], ports[c][j]
            T[c, p, q] = {0} if p == q else {len(P) - 1 for P in nx.all_simple_paths(H, p, q)}
    B = nx.MultiGraph(); B.add_nodes_from(range(len(sizes)))
    for a, b in links: B.add_edge(cell[a], cell[b], ends={cell[a]: a, cell[b]: b})
    D = nx.Graph()  # base is simple by construction; check
    assert not any(B.number_of_edges(u, v) > 1 for u, v in B.edges()), 'parallel links'
    end = {(cell[a], cell[b]): (a, b) for a, b in links}; end.update({(cell[b], cell[a]): (b, a) for a, b in links})
    nbase = 0
    for cyc in nx.simple_cycles(nx.Graph(B)):
        if len(cyc) < 3: continue
        nbase += 1; S = {len(cyc)}
        for k, v in enumerate(cyc):
            u, w = cyc[k - 1], cyc[(k + 1) % len(cyc)]
            pin, pout = end[(v, u)][0], end[(v, w)][0]
            S = {s + t for s in S for t in T[v, pin, pout]}
        if any(dyadic(s) for s in S): ok = False; print('dyadic lift on base cycle', cyc); break
    short = [L for L in (4, 8, 16) if any(len(c) == L for c in nx.simple_cycles(G, length_bound=L))]
    if short: ok = False
    print(f'n={n} base cycles={nbase} short dyadic found={short} -> {"VERIFIED COUNTEREXAMPLE" if ok else "REJECTED"}')
