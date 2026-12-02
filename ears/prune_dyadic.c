/* geng PRUNE hook: reject a partial graph as soon as it has a cycle of length 8 or 16 through the newest vertex.
   "No C8/C16" is hereditary under vertex deletion, so pruning at every level is sound (C4 is excluded by geng -f). */
#include "gtools.h"
static int found;
static void walk(graph *g, int s, int v, int depth, setword used, int L) {
    setword nb;
    if (depth == L - 1) { if (g[v] & bit[s]) found = 1; return; }
    nb = g[v] & ~used;
    while (nb && !found) { int u = FIRSTBITNZ(nb); nb ^= bit[u]; walk(g, s, u, depth + 1, used | bit[u], L); }
}
int prune_dyadic(graph *g, int n, int maxn) {
    int L, v = n - 1; found = 0;
    for (L = 8; L <= 16 && L <= n && !found; L += 8) walk(g, v, v, 0, bit[v], L);
    return found;
}
