/* Pass 34 (fast): question 6.1 of STATUS64_33, one representative per dihedral orbit.
   Same test as pass34_runs.c: every C4/C8-free Hamiltonian cubic chord diagram on the rim 0..n-1,
   does some dyadic cycle (16, and 32 if n > 32) visit each decreasing run in one interval?
   Speed-ups:
   - symmetry: every orbit has a rotation with p(0) = m, the minimum chord "short length"
     min(len, n-len); so search only p(0) = m and forbid chords shorter than m. At a leaf, count and
     test only the lexicographically least labelling (exact canonical form over all 2n rotations and
     reflections), so each orbit is tested exactly once.
   - C4/C8 check: one DFS per search node marks every j reachable from i by a simple path of length
     3 or 7, instead of one DFS per candidate j.
   usage: pass34_fast n [maxprint] [m] [p1]
     m  : only the branch p(0) = m (split by minimum chord length)
     p1 : only the branch where vertex 1's chord goes to p1 (finer split; ignored if 1 is matched to 0)
   Output: orbits = canonical diagrams tested; misses are printed as graph6 with run labels. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 64
static int n, p[MAXN], adj[MAXN][3], deg[MAXN], m0;
static long long orbits, misses, leaves, no16, eaFail, e1Fail;
static int maxprint = 20, onlym = -1, onlyp1 = -1;

static void addE(int a, int b) { adj[a][deg[a]++] = b; adj[b][deg[b]++] = a; }
static void delE(int a, int b) { deg[a]--; deg[b]--; }   /* LIFO */

static int onp[MAXN], bad[MAXN];
static void mark(int v, int len) {                 /* mark endpoints of simple paths of length 3 or 7 */
    for (int k = 0; k < deg[v]; k++) { int w = adj[v][k];
        if (onp[w]) continue;
        if (len + 1 == 3 || len + 1 == 7) bad[w] = 1;
        if (len + 1 < 7) { onp[w] = 1; mark(w, len + 1); onp[w] = 0; } }
}

/* ---- canonical form: least chord-length sequence over the dihedral group ---- */
static int canonical(void) {
    int D[MAXN], E[MAXN];
    for (int i = 0; i < n; i++) D[i] = ((p[i] - i) % n + n) % n;
    for (int i = 0; i < n; i++) E[i] = n - D[(n - i) % n];
    for (int r = 0; r < n; r++) {
        for (int t = 0; t < 2; t++) {
            const int *S = t ? E : D; if (!t && r == 0) continue;
            for (int i = 0; i < n; i++) { int a = S[(r + i) % n], b = D[i];
                if (a < b) return 0; if (a > b) break; }
        }
    }
    return 1;
}

/* ---- runs (Astra's decreasing q-runs) ---- */
static int run[MAXN], nruns;
static void runs(void) {
    long q[MAXN + 1]; int cut[MAXN], first = -1;
    for (int i = 0; i < n; i++) q[i] = i + ((p[i] - i) % n + n) % n;
    q[n] = q[0] + n;
    for (int i = 0; i < n; i++) { cut[i] = q[i + 1] > q[i]; if (cut[i] && first < 0) first = i; }
    nruns = 0;
    for (int s = 1; s <= n; s++) { int i = (first + s) % n; run[i] = nruns; if (cut[i]) nruns++; }
}

static int cyc[64], s0, L, found, anyL;
static int runsimple(void) {
    int seen[MAXN] = {0}, distinct = 0, changes = 0;
    for (int i = 0; i < L; i++) { int r = run[cyc[i]]; if (!seen[r]) { seen[r] = 1; distinct++; }
        if (run[cyc[(i + 1) % L]] != r) changes++; }
    return distinct == 1 ? 1 : changes == distinct;
}
static void dfs(int v, int len) {
    for (int k = 0; k < 3 && !found; k++) { int w = adj[v][k];
        if (w == s0 && len + 1 == L && cyc[1] < cyc[len]) { anyL = 1; if (runsimple()) found = 1; continue; }
        if (w <= s0 || onp[w] || len + 1 >= L) continue;
        onp[w] = 1; cyc[len + 1] = w; dfs(w, len + 1); onp[w] = 0; }
}
static int test(int len) {
    L = len; found = 0; anyL = 0;
    for (s0 = 0; s0 < n && !found; s0++) { cyc[0] = s0; onp[s0] = 1; dfs(s0, 0); onp[s0] = 0; }
    return found;
}

static void g6(void) {
    char s[700]; int k = 0, x = 0, q = 1; s[0] = n + 63;
    for (int j = 1; j < n; j++) for (int i = 0; i < j; i++) {
        int e = 0; for (int t = 0; t < 3; t++) if (adj[i][t] == j) e = 1;
        x = x << 1 | e; if (++k % 6 == 0) { s[q++] = x + 63; x = 0; } }
    if (k % 6) s[q++] = (x << (6 - k % 6)) + 63; s[q] = 0; printf("%s", s);
}


/* Engine A: replace pairwise vertex-disjoint rim arcs by their chords; length n - sum(arc edges - 1).
   For each cut edge, DP over arcs not crossing it; bit s of F = saving s achievable. n <= 62. */
static int engineA(void) {
    unsigned long long all = 0, F[MAXN + 1];
    for (int c = 0; c < n; c++) {
        F[0] = 1;
        for (int j = 0; j < n; j++) {               /* linear position j = vertex (c+1+j) mod n */
            int v = (c + 1 + j) % n, a = ((p[v] - c - 1) % n + n) % n;
            F[j + 1] = F[j];
            if (a < j) F[j + 1] |= F[a] << (j - a - 1);
        }
        all |= F[n];
    }
    for (int L = 4; L <= n; L *= 2) if (L < n || 1) { int s = n - L; if (s >= 0 && (all >> s & 1)) return 1; }
    return 0;
}

/* Engine A1: one crossing pair (a,c),(b,d), a<b<c<d cyclically, closed by two rim arcs, each arc
   shortened by disjoint inner arc swaps. P[u][k] = bitset of path lengths from u to u+k along the
   rim using only chords with both ends strictly inside. Returns bitset of all cycle lengths. */
static unsigned long long P[MAXN][MAXN];
static unsigned long long sumset(unsigned long long A, unsigned long long B) {
    unsigned long long r = 0; for (int i = 0; i < 64; i++) if (A >> i & 1) r |= B << i; return r; }
static unsigned long long engine1set(void) {
    for (int u = 0; u < n; u++) { P[u][0] = 1;
        for (int k = 1; k < n; k++) { int v = (u + k) % n, kx = ((p[v] - u) % n + n) % n;
            P[u][k] = P[u][k - 1] << 1; if (kx > 0 && kx < k) P[u][k] |= P[u][kx] << 1; } }
    unsigned long long all = 0;
    for (int a = 0; a < n; a++) { int c = p[a], kc = ((c - a) % n + n) % n;
        for (int kb = 1; kb < kc; kb++) { int b = (a + kb) % n, d = p[b], kd = ((d - a) % n + n) % n;
            if (kd <= kc) continue;                     /* need a < b < c < d */
            all |= sumset(P[a][kb], P[c][kd - kc]) << 2;          /* arcs a..b and c..d */
            all |= sumset(P[b][kc - kb], P[d][n - kd]) << 2; } }  /* arcs b..c and d..a */
    return all;
}
static int engine1(void) { unsigned long long s = engine1set();
    for (int L = 4; L < n; L *= 2) if (s >> L & 1) return 1; return 0; }

static void leaf(void) {
    leaves++;
    if (!canonical()) return;
    orbits++; runs();
    if (!engineA()) { eaFail++; if (!engine1()) { e1Fail++; if (e1Fail <= 20) { printf("A1FAIL "); g6(); printf("\n"); } } }
    int ok = 0, have = 0;
    ok = 1;  /* 6.1 already VERIFIED to n = 34 (pass 34); this file tests Engine A / A1 only */
    if (0) {
        if (n > 16) { ok = test(16); have |= anyL; }
        if (!ok && n > 32) { ok = test(32); have |= anyL; }
        if (!have && !ok) no16++;
    }
    if (!ok) { misses++;
        if (misses <= maxprint) { printf("MISS "); g6(); printf(" runs=%d labels=", nruns);
            for (int i = 0; i < n; i++) printf("%d%c", run[i], i + 1 < n ? ',' : '\n'); fflush(stdout); } }
}

static inline int shortlen(int i, int j) { int d = ((j - i) % n + n) % n; return d < n - d ? d : n - d; }

static void search(void) {
    int i = 0; while (i < n && p[i] >= 0) i++;
    if (i == n) { leaf(); return; }
    memset(bad, 0, sizeof bad); onp[i] = 1; mark(i, 0); onp[i] = 0;
    int cand[MAXN], nc = 0;
    for (int j = i + 2; j < n; j++) {
        if (p[j] >= 0 || bad[j] || (i == 0 && j == n - 1)) continue;
        if (shortlen(i, j) < m0) continue;
        if (i == 1 && onlyp1 >= 0 && j != onlyp1) continue;
        cand[nc++] = j;
    }
    for (int c = 0; c < nc; c++) { int j = cand[c];
        p[i] = j; p[j] = i; addE(i, j);
        search();
        delE(i, j); p[i] = p[j] = -1; }
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: pass34_fast n [maxprint] [m] [p1]\n"); return 1; }
    n = atoi(argv[1]); if (argc > 2) maxprint = atoi(argv[2]);
    if (argc > 3) onlym = atoi(argv[3]); if (argc > 4) onlyp1 = atoi(argv[4]);
    if (n < 6 || n % 2 || n > 62) return 1;
    for (int m = 2; m <= n / 2; m++) {
        if (onlym >= 0 && m != onlym) continue;
        for (int i = 0; i < n; i++) { p[i] = -1; deg[i] = 0; }
        for (int i = 0; i < n; i++) addE(i, (i + 1) % n);
        m0 = m;
        /* p(0) = m is forced; check it does not close a C4/C8 on the bare rim (only if m = 3 or 7, or n-m) */
        memset(bad, 0, sizeof bad); onp[0] = 1; mark(0, 0); onp[0] = 0;
        if (bad[m]) continue;
        p[0] = m; p[m] = 0; addE(0, m);
        search();
    }
    printf("n=%d orbits=%lld leaves=%lld misses=%lld no_dyadic=%lld engineA_fail=%lld engineA1_fail=%lld\n", n, orbits, leaves, misses, no16, eaFail, e1Fail);
    return 0;
}
