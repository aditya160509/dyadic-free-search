/* PRUNE for geng: reject any graph containing a 4-cycle or 8-cycle.  Hereditary, so only cycles
   through the newest vertex n-1 need checking (geng guarantees n-1 already passed). */
#include "gtools.h"
static int s0, nn; static graph *G;
static int dfs(int v, setword used, int d) {
  setword nb = G[v];
  while (nb) { int w = FIRSTBITNZ(nb); nb ^= bit[w];
    if (w == s0) { if (d + 1 == 4 || d + 1 == 8) return 1; continue; }
    if ((used & bit[w]) || d + 1 >= 8) continue;
    if (dfs(w, used | bit[w], d + 1)) return 1; }
  return 0;
}
int prune48(graph *g, int n, int maxn) {
  G = g; nn = n; s0 = n - 1;
  return dfs(s0, bit[s0], 0);
}
