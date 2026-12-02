/* geng PRUNE hook for B4 hub graphs (C145).
   Rejects a partial graph if (1) it has a C8 or C16 through the newest vertex (C4 is excluded by geng -f), or
   (2) some vertex of degree >= 4 has a neighbour of degree >= 4.
   Both are hereditary: geng's partial graphs are induced subgraphs of the final graph, so degrees only grow and cycles persist.
   At full size it also requires at least one vertex of degree >= 4 (replaces b4filter.py). */
#include "gtools.h"
static int found;
static void walk(graph *g, int s, int v, int depth, setword used, int L) {
    setword nb;
    if (depth == L - 1) { if (g[v] & bit[s]) found = 1; return; }
    nb = g[v] & ~used;
    while (nb && !found) { int u = FIRSTBITNZ(nb); nb ^= bit[u]; walk(g, s, u, depth + 1, used | bit[u], L); }
}
int prune_b4(graph *g, int n, int maxn) {
    int L, v, high = 0; setword hi = 0;
    for (v = 0; v < n; v++) if (POPCOUNT(g[v]) >= 4) hi |= bit[v];
    for (v = 0; v < n; v++) if ((hi & bit[v]) && (g[v] & hi)) return 1;
#ifndef NOCYC
    found = 0; v = n - 1;
    for (L = 8; L <= 16 && L <= n && !found; L += 8) walk(g, v, v, 0, bit[v], L);
    if (found) return 1;
#endif
    if (n == maxn && !hi) return 1;
    return 0;
}
