/* With REQLONG (default 1) an accepted graph must also have a cycle of length >= 33.
   Pass 32 32-cycle barrier test (n up to 63): as pass32_anneal.c, plus a 32-cycle check.
   Energy adds 20 if a 32-cycle exists, checked only when the 4/8/16 part is 0.
   Pass 32 scaling test: simulated annealing over 2-connected graphs with a fixed degree
   sequence (d vertices of degree 2, n-d of degree 3, n <= 31), using double-edge swaps.
   Energy = #cycles of length 4, 8, 16 (each counted twice, once per direction)
          + 50 if not 2-connected.
   Prints graph6 of every energy-0 graph found.  One-sided: finding one proves existence;
   failing proves nothing.  usage: anneal n d iters seed */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef REQLONG
#define REQLONG 1
#endif
static int n, d, deg[64], adj[64][3], s0, onpath[64], dist0[64], found32; static long cnt;
static void dfs(int v, int len) {
    for (int i = 0; i < deg[v]; i++) { int w = adj[v][i];
        if (w == s0 && len >= 2) { int L = len + 1; if (L == 4 || L == 8 || L == 16) cnt++; continue; }
        if (w <= s0 || onpath[w] || len >= 15) continue;
        onpath[w] = 1; dfs(w, len + 1); onpath[w] = 0; }
}
static int disc[64], low[64], tm, cut;
static void art(int v, int p) { disc[v] = low[v] = ++tm; int ch = 0;
    for (int i = 0; i < deg[v]; i++) { int w = adj[v][i]; if (w == p) continue;
        if (disc[w]) { if (disc[w] < low[v]) low[v] = disc[w]; }
        else { ch++; art(w, v); if (low[w] < low[v]) low[v] = low[w]; if (p >= 0 && low[w] >= disc[v]) cut = 1; } }
    if (p < 0 && ch > 1) cut = 1; }
static int biconn(void) { memset(disc, 0, sizeof disc); tm = 0; cut = 0; art(0, -1);
    for (int v = 0; v < n; v++) if (!disc[v]) return 0; return !cut; }
static void dfs32(int v, int len) {
    if (found32) return;
    for (int i = 0; i < deg[v]; i++) { int w = adj[v][i];
        if (w == s0 && len == 31) { found32 = 1; return; }
        if (w <= s0 || onpath[w] || len >= 31 || dist0[w] > 31 - len) continue;
        onpath[w] = 1; dfs32(w, len + 1); onpath[w] = 0; if (found32) return; }
}
static int has32(void) { found32 = 0; memset(onpath, 0, sizeof onpath);
    for (s0 = 0; s0 < n && !found32; s0++) {
        int q[64], h = 0, t = 0; for (int v = 0; v < n; v++) dist0[v] = 99;
        dist0[s0] = 0; q[t++] = s0;   /* BFS distances to s0 among vertices >= s0 */
        while (h < t) { int u = q[h++]; for (int i = 0; i < deg[u]; i++) { int w = adj[u][i];
            if (w >= s0 && dist0[w] == 99) { dist0[w] = dist0[u] + 1; q[t++] = w; } } }
        onpath[s0] = 1; dfs32(s0, 0); onpath[s0] = 0; }
    return found32; }
static int foundlong;
static void dfslong(int v, int len) {   /* any cycle of length >= 33 through s0 (s0 minimal) */
    if (foundlong) return;
    for (int i = 0; i < deg[v]; i++) { int w = adj[v][i];
        if (w == s0 && len >= 32) { foundlong = 1; return; }
        if (w <= s0 || onpath[w]) continue;
        onpath[w] = 1; dfslong(w, len + 1); onpath[w] = 0; if (foundlong) return; } }
static int haslong(void) { foundlong = 0; memset(onpath, 0, sizeof onpath);
    for (s0 = 0; s0 < n && !foundlong; s0++) { onpath[s0] = 1; dfslong(s0, 0); onpath[s0] = 0; }
    return foundlong; }
static long energy(void) { cnt = 0; memset(onpath, 0, sizeof onpath);
    for (s0 = 0; s0 < n; s0++) { onpath[s0] = 1; dfs(s0, 0); onpath[s0] = 0; }
    long E = cnt + (biconn() ? 0 : 50); if (E == 0 && n >= 32 && has32()) E = 20;
    if (E == 0 && REQLONG && !haslong()) E = 10;  /* require circumference >= 33 */
    return E; }
static int has(int a, int b) { for (int i = 0; i < deg[a]; i++) if (adj[a][i] == b) return 1; return 0; }
static void rep(int a, int o, int nw) { for (int i = 0; i < deg[a]; i++) if (adj[a][i] == o) { adj[a][i] = nw; return; } }
static void g6(void) { char s[400]; int k = 0, x = 0, p = 1; s[0] = n + 63;
    for (int j = 1; j < n; j++) for (int i = 0; i < j; i++) { x = x << 1 | has(i, j); if (++k % 6 == 0) { s[p++] = x + 63; x = 0; } }
    if (k % 6) s[p++] = (x << (6 - k % 6)) + 63; s[p] = 0; printf("%s\n", s); fflush(stdout); }
static int init(void) { int stubs[192], m = 0;
    for (int v = 0; v < n; v++) { int t = v < d ? 2 : 3; for (int j = 0; j < t; j++) stubs[m++] = v; }
    for (int tries = 0; tries < 100000; tries++) {
        for (int i = m - 1; i > 0; i--) { int j = rand() % (i + 1), t = stubs[i]; stubs[i] = stubs[j]; stubs[j] = t; }
        memset(deg, 0, sizeof deg); int ok = 1;
        for (int i = 0; i < m && ok; i += 2) { int a = stubs[i], b = stubs[i + 1];
            if (a == b || has(a, b)) ok = 0; else { adj[a][deg[a]++] = b; adj[b][deg[b]++] = a; } }
        if (ok) return 1; }
    return 0; }
int main(int argc, char **argv) {
    n = atoi(argv[1]); d = atoi(argv[2]); long iters = atol(argv[3]); srand(atoi(argv[4]));
    if ((3 * n - d) % 2) { fprintf(stderr, "parity\n"); return 1; }
    long found = 0;
    for (int restart = 0; ; restart++) {
        if (!init()) return 1; long E = energy(); double T = 2.0;
        for (long it = 0; it < iters; it++) {
            T = 2.0 * (1.0 - (double)it / iters) + 0.05;
            int a = rand() % n, b = adj[a][rand() % deg[a]], c = rand() % n, e = adj[c][rand() % deg[c]];
            if (a == c || a == e || b == c || b == e) continue;
            if (rand() & 1) { int t = c; c = e; e = t; }      /* new edges a-c, b-e */
            if (has(a, c) || has(b, e)) continue;
            rep(a, b, c); rep(b, a, e); rep(c, e, a); rep(e, c, b);
            long E2 = energy();
            if (E2 <= E || exp((E - E2) / T) > (double)rand() / RAND_MAX) E = E2;
            else { rep(a, c, b); rep(b, e, a); rep(c, a, e); rep(e, b, c); }
            if (E == 0) { g6(); found++; break; }
        }
        if (found >= 5 || restart >= 200) break;
    }
    fprintf(stderr, "n=%d d=%d found=%ld\n", n, d, found); return 0;
}
