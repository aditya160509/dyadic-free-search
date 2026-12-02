"""LIL slice runner: stdin graph6 cubic graphs; for each 3-connected one, check (a) some edge has a wide interval
[a,b], b>=2a (parity-aware) in its through-edge cycle spectrum, (b) every edge does. Prints failures + summary."""
import sys, subprocess, networkx as nx
def lengths(H, x, y):
    E = list(H.edges()); L = H.number_of_nodes()
    s = f"{L} {len(E)}\n" + "".join(f"{u} {v}\n" for u, v in E) + f"1\n{x} {y}\n"
    out = subprocess.run(['./pd_gaps', str(L)], input=s, capture_output=True, text=True).stdout
    return [int(t) for t in out.split('lengths')[1].split('|')[0].split()]
def has_wide(C):
    C = sorted(set(C)); S = set(C); st = 2 if all((c - C[0]) % 2 == 0 for c in C) else 1
    for a in C:
        b = a
        while b + st in S: b += st
        if b >= 2 * a and (st == 1 or a % 2 == 0): return True
    return False
tot = some = every = 0
for line in sys.stdin:
    G = nx.convert_node_labels_to_integers(nx.from_graph6_bytes(line.strip().encode()))
    if nx.node_connectivity(G) < 3: continue
    tot += 1; ok = []
    for x, y in G.edges():
        H = G.copy(); H.remove_edge(x, y); ok.append(has_wide([s + 1 for s in lengths(H, x, y)]))
    if not any(ok): some += 1; print("NOSOME", line.strip(), flush=True)
    if not all(ok): every += 1; print("NOTEVERY", line.strip(), sum(not o for o in ok), flush=True)
print(f"SUMMARY tot={tot} no_wide_edge={some} not_every_edge={every}")
