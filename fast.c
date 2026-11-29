/* Fast dyadic-free search (Pass 32, run 3).
   Simulated annealing over graphs with a fixed degree sequence: d vertices of degree 2,
   n-d of degree 3 (n <= 63), moved by double-edge swaps (degrees preserved).

   Energy = #cycles of length 4, 8, 16           (each cycle counted once)
          + 50 if not 2-connected
          + 20 if the short part is 0 but a 32-cycle exists          (n >= 32)
          + 10 if additionally REQLONG and no cycle of length >= 33  (circumference > 32)

   Speed: the short-cycle count is updated INCREMENTALLY. A swap ab,cd -> ac,bd changes only
   cycles through the four touched edges, so
     old = P(a,b; G) + P(c,d; G-ab)       new = P(a,c; G'-bd) + P(b,d; G')
   where P(u,v; H) = #u-v paths in H of length 3, 7 or 15 (cycle length minus the edge).
   Paths are counted by DFS pruned with BFS distances to the target.
   Build with -DCHECK to verify the incremental count against a full recount every move.

   usage: fast n d iters seed [maxfound]
   Prints graph6 of each accepted graph; a summary line goes to stderr. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifndef REQLONG
#define REQLONG 1
#endif
#define MAXN 64
static int n, d, deg[MAXN], adj[MAXN][3];
static unsigned long long rng = 88172645463325252ULL;
static inline unsigned long long xr(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
static inline int rnd(int m) { return (int)(xr() % (unsigned long long)m); }
static inline double urand(void) { return (xr() >> 11) * (1.0 / 9007199254740992.0); }

static inline int has(int a, int b) { for (int i = 0; i < deg[a]; i++) if (adj[a][i] == b) return 1; return 0; }
static inline void addE(int a, int b) { adj[a][deg[a]++] = b; adj[b][deg[b]++] = a; }
static inline void delhalf(int a, int b) { for (int i = 0; i < deg[a]; i++) if (adj[a][i] == b) { adj[a][i] = adj[a][--deg[a]]; return; } }
static inline void delE(int a, int b) { delhalf(a, b); delhalf(b, a); }

/* ---- P(u,v): u-v paths of length 3, 7, 15 ---- */
static int dist[MAXN], onp[MAXN], tgt; static long pc;
static void bfs(int src) {
    int q[MAXN], h = 0, t = 0; for (int i = 0; i < n; i++) dist[i] = 99;
    dist[src] = 0; q[t++] = src;
    while (h < t) { int u = q[h++]; for (int i = 0; i < deg[u]; i++) { int w = adj[u][i]; if (dist[w] == 99) { dist[w] = dist[u] + 1; q[t++] = w; } } }
}
static void pdfs(int v, int len) {               /* len = edges so far; max 15 */
    for (int i = 0; i < deg[v]; i++) { int w = adj[v][i];
        if (w == tgt) { int L = len + 1; if (L == 3 || L == 7 || L == 15) pc++; continue; }
        if (onp[w] || len + 1 + dist[w] > 15) continue;
        onp[w] = 1; pdfs(w, len + 1); onp[w] = 0; }
}
static long P(int u, int v) { bfs(v); tgt = v; pc = 0; onp[u] = 1; pdfs(u, 0); onp[u] = 0; return pc; }

/* ---- full recount (initialisation and CHECK) ---- */
static int s0; static long fc;
static void fdfs(int v, int len) {
    for (int i = 0; i < deg[v]; i++) { int w = adj[v][i];
        if (w == s0 && len >= 2) { int L = len + 1; if (L == 4 || L == 8 || L == 16) fc++; continue; }
        if (w <= s0 || onp[w] || len >= 15) continue;
        onp[w] = 1; fdfs(w, len + 1); onp[w] = 0; }
}
static long fullshort(void) { fc = 0; for (s0 = 0; s0 < n; s0++) { onp[s0] = 1; fdfs(s0, 0); onp[s0] = 0; } return fc / 2; }

/* ---- 2-connectivity ---- */
static int disc[MAXN], low[MAXN], tm, cut;
static void art(int v, int p) { disc[v] = low[v] = ++tm; int ch = 0;
    for (int i = 0; i < deg[v]; i++) { int w = adj[v][i]; if (w == p) continue;
        if (disc[w]) { if (disc[w] < low[v]) low[v] = disc[w]; }
        else { ch++; art(w, v); if (low[w] < low[v]) low[v] = low[w]; if (p >= 0 && low[w] >= disc[v]) cut = 1; } }
    if (p < 0 && ch > 1) cut = 1; }
static int biconn(void) { memset(disc, 0, sizeof disc); tm = 0; cut = 0; art(0, -1);
    for (int v = 0; v < n; v++) if (!disc[v]) return 0; return !cut; }

/* ---- 32-cycle and long-cycle checks (only at short-energy 0) ----
   Witness caching: the last cycle found is kept; if all its edges still exist the answer is
   known in O(length), so a full search runs only when a move destroyed the witness. */
static int found, pathv[MAXN];
static int w32[33], w32ok, wl[MAXN + 1], wllen, wlok;
static int witness_alive(const int *c, int len) { for (int i = 0; i < len; i++) if (!has(c[i], c[(i + 1) % len])) return 0; return 1; }
static void d32(int v, int len) { if (found) return;
    for (int i = 0; i < deg[v]; i++) { int w = adj[v][i];
        if (w == s0 && len == 31) { found = 1; memcpy(w32, pathv, 32 * sizeof(int)); return; }
        if (w <= s0 || onp[w] || len >= 31 || dist[w] > 31 - len) continue;
        onp[w] = 1; pathv[len + 1] = w; d32(w, len + 1); onp[w] = 0; if (found) return; } }
static int has32(void) {
    if (w32ok && witness_alive(w32, 32)) return 1;
    found = 0;
    for (s0 = 0; s0 < n && !found; s0++) {
        int q[MAXN], h = 0, t = 0; for (int v = 0; v < n; v++) dist[v] = 99;
        dist[s0] = 0; q[t++] = s0;
        while (h < t) { int u = q[h++]; for (int i = 0; i < deg[u]; i++) { int w = adj[u][i];
            if (w >= s0 && dist[w] == 99) { dist[w] = dist[u] + 1; q[t++] = w; } } }
        pathv[0] = s0; onp[s0] = 1; d32(s0, 0); onp[s0] = 0; }
    w32ok = found; return found; }
static void dlong(int v, int len) { if (found) return;
    for (int i = 0; i < deg[v]; i++) { int w = adj[v][i];
        if (w == s0 && len >= 32) { found = 1; wllen = len + 1; memcpy(wl, pathv, wllen * sizeof(int)); return; }
        if (w <= s0 || onp[w]) continue;
        onp[w] = 1; pathv[len + 1] = w; dlong(w, len + 1); onp[w] = 0; if (found) return; } }
static int haslong(void) {
    if (wlok && witness_alive(wl, wllen)) return 1;
    found = 0; for (s0 = 0; s0 < n && !found; s0++) { pathv[0] = s0; onp[s0] = 1; dlong(s0, 0); onp[s0] = 0; }
    wlok = found; return found; }

static long extra(long Es, int bc) {           /* penalties beyond short cycles */
    if (!bc) return 50;
    if (Es) return 0;
    if (n >= 32 && has32()) return 20;
    if (REQLONG && !haslong()) return 10;
    return 0; }

static void g6(void) { char s[700]; int k = 0, x = 0, p = 1; s[0] = n + 63;
    for (int j = 1; j < n; j++) for (int i = 0; i < j; i++) { x = x << 1 | has(i, j); if (++k % 6 == 0) { s[p++] = x + 63; x = 0; } }
    if (k % 6) s[p++] = (x << (6 - k % 6)) + 63; s[p] = 0; printf("%s\n", s); fflush(stdout); }

static int init(void) { int st[3 * MAXN], m = 0;
    for (int v = 0; v < n; v++) { int t = v < d ? 2 : 3; for (int j = 0; j < t; j++) st[m++] = v; }
    for (int tries = 0; tries < 1000000; tries++) {
        for (int i = m - 1; i > 0; i--) { int j = rnd(i + 1), t = st[i]; st[i] = st[j]; st[j] = t; }
        memset(deg, 0, sizeof deg); int ok = 1;
        for (int i = 0; i < m && ok; i += 2) { int a = st[i], b = st[i + 1];
            if (a == b || has(a, b)) ok = 0; else addE(a, b); }
        if (ok) return 1; }
    return 0; }

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: fast n d iters seed [maxfound]\n"); return 1; }
    n = atoi(argv[1]); d = atoi(argv[2]); long iters = atol(argv[3]);
    rng ^= (unsigned long long)atoll(argv[4]) * 0x9E3779B97F4A7C15ULL; for (int i = 0; i < 20; i++) xr();
    int maxfound = argc > 5 ? atoi(argv[5]) : 5;
    if (n > MAXN - 1 || d > n || (3 * n - d) % 2) { fprintf(stderr, "bad n/d\n"); return 1; }
    long nfound = 0, moves = 0;
    for (int restart = 0; restart < 1000 && nfound < maxfound; restart++) {
        if (!init()) return 1;
        w32ok = wlok = 0;
        long Es = fullshort(); int bc = biconn(); long Ex = extra(Es, bc), E = Es + Ex;
        for (long it = 0; it < iters; it++) {
            double T = 2.0 * (1.0 - (double)it / iters) + 0.05;
            int a = rnd(n), b = adj[a][rnd(deg[a])], c = rnd(n), e = adj[c][rnd(deg[c])];
            if (a == c || a == e || b == c || b == e) continue;
            if (xr() & 1) { int t = c; c = e; e = t; }          /* new edges a-c, b-e */
            if (has(a, c) || has(b, e)) continue;
            moves++;
            long old = P(a, b); delE(a, b);
            old += P(c, e);     delE(c, e);
            addE(a, c); long nw = P(a, c);
            addE(b, e); nw += P(b, e);
            long Es2 = Es - old + nw; int bc2 = biconn(); long Ex2 = extra(Es2, bc2), E2 = Es2 + Ex2;
#ifdef CHECK
            long chk = fullshort(); if (chk != Es2) { fprintf(stderr, "MISMATCH it=%ld inc=%ld full=%ld\n", it, Es2, chk); return 2; }
#endif
            if (E2 <= E || exp((E - E2) / T) > urand()) { Es = Es2; bc = bc2; Ex = Ex2; E = E2; }
            else { delE(a, c); delE(b, e); addE(a, b); addE(c, e); }
            if (E == 0) { g6(); nfound++; break; }
        }
    }
    fprintf(stderr, "n=%d d=%d found=%ld moves=%ld\n", n, d, nfound, moves);
    return 0;
}
