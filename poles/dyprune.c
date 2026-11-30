/* Claude: geng PRUNE hook -- reject any intermediate graph with a C8 or C16 through the newest vertex.
   With geng -f (no C4) the outputs are exactly the graphs with no 4-, 8- or 16-cycle (n < 32). */
#include "gtools.h"
static graph *G; static int V, L; static setword used;
static int dfs(int u, int depth){            /* path v..u of 'depth' edges, used = vertices on path */
    setword nb = G[u] & ~used;
    if (depth == L-1 && (G[u] & bit[V])) return 1;     /* close cycle back to V */
    if (depth >= L-1) return 0;
    nb &= ~bit[V];
    while (nb){ int w = FIRSTBITNZ(nb); nb ^= bit[w];
        used |= bit[w]; if (dfs(w, depth+1)) return 1; used ^= bit[w]; }
    return 0;
}
int dyprune(graph *g, int n, int maxn){
    static const int Ls[2] = {8,16}; G = g; V = n-1;
    for (int i = 0; i < 2; i++){ L = Ls[i]; if (L > n) break;
        used = bit[V]; if (dfs(V, 0)) return 1; }
    return 0;
}
