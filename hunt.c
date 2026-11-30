/* hunt.c — Erdős #64 counterexample hunt in the gadget-blow-up space.
 *
 * Physical graph = cells (3-port gadgets: ports have degree 2 inside the cell, all other
 * vertices degree 3) placed on the vertices of a simple cubic base graph B; each base edge
 * is one link between a port of one cell and a port of the other.  Every physical vertex has
 * degree 3.
 *
 * Exactness: a cell has only 3 ports, so a physical cycle visits a cell at most once
 * (each visit uses 2 of its 3 links).  Hence every physical cycle is either
 *   (a) a cycle inside one cell, or
 *   (b) a simple base cycle C with one internal port-to-port path per cell on C,
 * and the lengths of type (b) are exactly  sum_{v in C} T_v(in,out)  +  |C|  (links),
 * where T_v(i,j) = set of lengths of simple paths between ports i,j inside cell v and
 * the choices in different cells are independent (cells are disjoint).
 * Cells are kept internally dyadic-free, so the graph is a counterexample iff
 * no base cycle's length set contains a power of two.  The energy counts base cycles
 * whose length set meets {4, 8, 16, ...}: E = 0 is an exact certificate (re-verified
 * independently by verify_hunt.py).
 *
 * Search: population of annealing chains (moves: re-orient a cell, change a cell type,
 * base double-edge swap); every EPOCH steps the worst half is replaced by mutated copies
 * of the best half (evolutionary selection).
 *
 * usage: hunt N sizes seed seconds [pop]
 *   N      base order (even), e.g. 20..40
 *   sizes  comma list of cell sizes (odd, 1..41), e.g. 1,3,7,9,15
 *   seed   RNG seed;  seconds = wall-clock budget;  pop = chains (default 8)
 * Output: "BEST" progress lines to stderr; certificates "HIT n=... edges ..." to stdout.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>

#define MAXH 41          /* max cell size */
#define MAXN 64          /* max base order */
#define MAXLIB 256
#define WMAX 40          /* bitset words: physical lengths < 64*WMAX = 2560 */

/* ---------------- RNG ---------------- */
static uint64_t rs;
static inline uint64_t rnd(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return rs; }
static inline int rn(int k) { return (int)(rnd() % (uint64_t)k); }
static inline double ru(void) { return (rnd() >> 11) * (1.0 / 9007199254740992.0); }

/* ---------------- cells ---------------- */
typedef struct {
    int h;                      /* vertices; ports are 0,1,2 (for h==1 all ports = vertex 0) */
    int nt[3][3];               /* number of transit lengths per ordered pair */
    unsigned char t[3][3][MAXH];/* transit lengths (edges inside the cell) */
    int adj[MAXH][3], deg[MAXH];
} Cell;
static Cell lib[MAXLIB]; static int nlib;

static int ch, cadj[MAXH][3], cdeg[MAXH], onp[MAXH], cs0; static long ccnt;
static int cell_has(int a, int b) { for (int i = 0; i < cdeg[a]; i++) if (cadj[a][i] == b) return 1; return 0; }
static void cdfs(int v, int len) {            /* internal cycles through cs0 (min vertex) */
    for (int i = 0; i < cdeg[v]; i++) { int w = cadj[v][i];
        if (w == cs0 && len >= 2) { int L = len + 1; if ((L & (L - 1)) == 0 && L >= 4) ccnt++; continue; }
        if (w <= cs0 || onp[w]) continue; onp[w] = 1; cdfs(w, len + 1); onp[w] = 0; } }
static long cell_dyadic(void) { ccnt = 0; memset(onp, 0, sizeof onp);
    for (cs0 = 0; cs0 < ch; cs0++) { onp[cs0] = 1; cdfs(cs0, 0); onp[cs0] = 0; } return ccnt; }
static uint64_t pmask; static int ptgt;
static void pdfs(int v, int len) { if (v == ptgt) { pmask |= 1ULL << len; return; }
    for (int i = 0; i < cdeg[v]; i++) { int w = cadj[v][i]; if (onp[w]) continue;
        onp[w] = 1; pdfs(w, len + 1); onp[w] = 0; } }
static int cell_connected(void) { int seen[MAXH] = {0}, q[MAXH], h = 0, t = 0; seen[0] = 1; q[t++] = 0;
    while (h < t) { int u = q[h++]; for (int i = 0; i < cdeg[u]; i++) if (!seen[cadj[u][i]]) { seen[cadj[u][i]] = 1; q[t++] = cadj[u][i]; } }
    return t == ch; }
static int random_cell_graph(int h) {   /* ports 0,1,2 degree 2, rest degree 3 */
    int stubs[3 * MAXH], m;
    for (int tries = 0; tries < 20000; tries++) {
        m = 0; for (int v = 0; v < h; v++) for (int j = 0; j < (v < 3 ? 2 : 3); j++) stubs[m++] = v;
        for (int i = m - 1; i > 0; i--) { int j = rn(i + 1), x = stubs[i]; stubs[i] = stubs[j]; stubs[j] = x; }
        memset(cdeg, 0, sizeof cdeg); int ok = 1;
        for (int i = 0; i < m && ok; i += 2) { int a = stubs[i], b = stubs[i + 1];
            if (a == b || cell_has(a, b)) ok = 0; else { cadj[a][cdeg[a]++] = b; cadj[b][cdeg[b]++] = a; } }
        if (ok && cell_connected()) return 1; }
    return 0; }
static void crep(int a, int o, int nw) { for (int i = 0; i < cdeg[a]; i++) if (cadj[a][i] == o) { cadj[a][i] = nw; return; } }
static int make_cell(int h, Cell *c) {
    memset(c, 0, sizeof *c); c->h = h;
    if (h == 1) { for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) if (i != j) { c->nt[i][j] = 1; c->t[i][j][0] = 0; } return 1; }
    if (h == 3) { /* triangle (truncation cell) */
        ch = 3; memset(cdeg, 0, sizeof cdeg);
        for (int a = 0; a < 3; a++) for (int b = a + 1; b < 3; b++) { cadj[a][cdeg[a]++] = b; cadj[b][cdeg[b]++] = a; }
    } else {
        ch = h; if (!random_cell_graph(h)) return 0;
        long E = cell_dyadic();
        for (int it = 0; it < 4000 && E > 0; it++) {     /* anneal internal dyadic cycles away */
            int a = rn(h), b = cadj[a][rn(cdeg[a])], x = rn(h), y = cadj[x][rn(cdeg[x])];
            if (a == x || a == y || b == x || b == y) continue;
            if (rn(2)) { int t = x; x = y; y = t; }
            if (cell_has(a, x) || cell_has(b, y)) continue;
            crep(a, b, x); crep(b, a, y); crep(x, y, a); crep(y, x, b);
            long E2 = cell_connected() ? cell_dyadic() : 1L << 40;
            if (E2 <= E || ru() < exp((E - E2) / 0.5)) E = E2;
            else { crep(a, x, b); crep(b, y, a); crep(x, a, y); crep(y, b, x); }
        }
        if (E > 0) return 0;
    }
    ch = h; if (cell_dyadic() > 0) return 0;
    for (int i = 0; i < 3; i++) for (int j = 0; j < 3; j++) if (i != j) {
        memset(onp, 0, sizeof onp); pmask = 0; ptgt = j; onp[i] = 1; pdfs(i, 0);
        if (!pmask) return 0;
        for (int L = 0; L < 64; L++) if (pmask >> L & 1) c->t[i][j][c->nt[i][j]++] = (unsigned char)L; }
    memcpy(c->adj, cadj, sizeof cadj); memcpy(c->deg, cdeg, sizeof cdeg);
    return 1; }

/* ---------------- state ---------------- */
typedef struct {
    int nb[MAXN][3];     /* base neighbours */
    int type[MAXN];      /* cell type per base vertex */
    int port[MAXN][3];   /* port used by base slot k at vertex v */
    long E;
} State;
static int N, W, nphys_max;
static uint64_t POW[WMAX], ALL[WMAX];

static int slot_of(const State *s, int v, int u) { for (int k = 0; k < 3; k++) if (s->nb[v][k] == u) return k; return -1; }

/* sumset: out = OR_{t in T} (in << (t+1)) */
static inline void addcell(uint64_t *out, const uint64_t *in, const unsigned char *t, int nt) {
    memset(out, 0, W * 8);
    for (int q = 0; q < nt; q++) { int sh = t[q] + 1, ws = sh >> 6, bs = sh & 63;
        for (int w = W - 1; w >= ws; w--) {
            uint64_t x = in[w - ws] << bs;
            if (bs && w - ws - 1 >= 0) x |= in[w - ws - 1] >> (64 - bs);
            out[w] |= x; } } }

static const State *cur; static int s0, a0, onb[MAXN]; static long hits;
static uint64_t stk[MAXN + 2][WMAX];
static void bdfs(int v, int inslot, int depth) {
    const Cell *cv = &lib[cur->type[v]]; int pin = cur->port[v][inslot];
    for (int k = 0; k < 3; k++) { if (k == inslot) continue;
        int w = cur->nb[v][k], pout = cur->port[v][k];
        if (w < s0) continue;
        if (w == s0) { int b = slot_of(cur, s0, v); if (b <= a0) continue;  /* each cycle once */
            uint64_t *A = stk[depth + 1]; addcell(A, stk[depth], cv->t[pin][pout], cv->nt[pin][pout]);
            /* close: transit through s0 from slot b (entry) to slot a0 (exit); links already counted */
            const Cell *cs = &lib[cur->type[s0]]; int pi = cur->port[s0][b], po = cur->port[s0][a0];
            uint64_t B[WMAX]; memset(B, 0, W * 8);
            for (int q = 0; q < cs->nt[pi][po]; q++) { int sh = cs->t[pi][po][q], ws = sh >> 6, bs = sh & 63;
                for (int x = W - 1; x >= ws; x--) { uint64_t y = A[x - ws] << bs; if (bs && x - ws - 1 >= 0) y |= A[x - ws - 1] >> (64 - bs); B[x] |= y; } }
            for (int x = 0; x < W; x++) ALL[x] |= B[x];
            for (int x = 0; x < W; x++) if (B[x] & POW[x]) { hits++; break; }
            continue; }
        if (onb[w]) continue;
        addcell(stk[depth + 1], stk[depth], cv->t[pin][pout], cv->nt[pin][pout]);
        onb[w] = 1; int ws = slot_of(cur, w, v); bdfs(w, ws, depth + 1); onb[w] = 0; } }
static long energy(const State *s) {
    cur = s; hits = 0; memset(onb, 0, sizeof onb);
    for (s0 = 0; s0 < N; s0++) { onb[s0] = 1;
        for (a0 = 0; a0 < 3; a0++) { int w = s->nb[s0][a0]; if (w <= s0) continue;
            memset(stk[0], 0, W * 8); stk[0][0] = 2;          /* the first link: length 1 */
            onb[w] = 1; bdfs(w, slot_of(s, w, s0), 0); onb[w] = 0; }
        onb[s0] = 0; }
    return hits; }

/* ---------------- base graph ---------------- */
static int bhas(const State *s, int a, int b) { for (int k = 0; k < 3; k++) if (s->nb[a][k] == b) return 1; return 0; }
static int bconnected(const State *s) { int seen[MAXN] = {0}, q[MAXN], h = 0, t = 0; seen[0] = 1; q[t++] = 0;
    while (h < t) { int u = q[h++]; for (int k = 0; k < 3; k++) { int w = s->nb[u][k]; if (!seen[w]) { seen[w] = 1; q[t++] = w; } } }
    return t == N; }
static void random_base(State *s) {
    for (;;) { int stubs[3 * MAXN], m = 0, dg[MAXN] = {0}, ok = 1;
        for (int v = 0; v < N; v++) for (int j = 0; j < 3; j++) stubs[m++] = v;
        for (int i = m - 1; i > 0; i--) { int j = rn(i + 1), x = stubs[i]; stubs[i] = stubs[j]; stubs[j] = x; }
        for (int v = 0; v < N; v++) for (int k = 0; k < 3; k++) s->nb[v][k] = -1;
        for (int i = 0; i < m && ok; i += 2) { int a = stubs[i], b = stubs[i + 1];
            if (a == b || bhas(s, a, b)) ok = 0; else { s->nb[a][dg[a]++] = b; s->nb[b][dg[b]++] = a; } }
        if (ok && bconnected(s)) break; }
    for (int v = 0; v < N; v++) { s->type[v] = rn(nlib); int p[3] = {0, 1, 2};
        for (int i = 2; i > 0; i--) { int j = rn(i + 1), x = p[i]; p[i] = p[j]; p[j] = x; }
        for (int k = 0; k < 3; k++) s->port[v][k] = p[k]; } }
static void brep(State *s, int a, int o, int nw) { for (int k = 0; k < 3; k++) if (s->nb[a][k] == o) { s->nb[a][k] = nw; return; } }
static int mutate(State *s) {          /* returns 1 if a move was applied */
    int r = rn(10), v = rn(N);
    if (r < 4) { int i = rn(3), j = rn(3); if (i == j) return 0; int x = s->port[v][i]; s->port[v][i] = s->port[v][j]; s->port[v][j] = x; return 1; }
    if (r < 7) { int t = rn(nlib); if (t == s->type[v]) return 0; s->type[v] = t; return 1; }
    int a = v, b = s->nb[a][rn(3)], c = rn(N), e = s->nb[c][rn(3)];
    if (a == c || a == e || b == c || b == e) return 0;
    if (rn(2)) { int t = c; c = e; e = t; }
    if (bhas(s, a, c) || bhas(s, b, e)) return 0;
    brep(s, a, b, c); brep(s, b, a, e); brep(s, c, e, a); brep(s, e, c, b);
    if (!bconnected(s)) { brep(s, a, c, b); brep(s, b, e, a); brep(s, c, a, e); brep(s, e, b, c); return 0; }
    return 1; }
static int physical_n(const State *s) { int t = 0; for (int v = 0; v < N; v++) t += lib[s->type[v]].h; return t; }

static void print_hit(const State *s) {
    int off[MAXN], t = 0; for (int v = 0; v < N; v++) { off[v] = t; t += lib[s->type[v]].h; }
    printf("HIT n=%d N=%d cells", t, N); for (int v = 0; v < N; v++) printf(" %d", lib[s->type[v]].h); printf(" edges");
    for (int v = 0; v < N; v++) { const Cell *c = &lib[s->type[v]];
        for (int x = 0; x < c->h; x++) for (int i = 0; i < c->deg[x]; i++) if (c->adj[x][i] > x) printf(" %d-%d", off[v] + x, off[v] + c->adj[x][i]); }
    for (int v = 0; v < N; v++) for (int k = 0; k < 3; k++) { int u = s->nb[v][k]; if (u < v) continue;
        int pu = s->port[u][slot_of(s, u, v)], pv = s->port[v][k];
        int xv = lib[s->type[v]].h == 1 ? 0 : pv, xu = lib[s->type[u]].h == 1 ? 0 : pu;
        printf(" %d-%d", off[v] + xv, off[u] + xu); }
    printf("\n"); fflush(stdout); }

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: hunt N sizes seed seconds [pop]\n"); return 1; }
    N = atoi(argv[1]); int seed = atoi(argv[3]); double budget = atof(argv[4]); int P = argc > 5 ? atoi(argv[5]) : 8;
    rs = 0x9E3779B97F4A7C15ULL ^ (uint64_t)seed * 0x100000001B3ULL; for (int i = 0; i < 20; i++) rnd();
    char szs[256]; snprintf(szs, sizeof szs, "%s", argv[2]); int sizes[64], ns = 0; for (char *p = strtok(szs, ","); p; p = strtok(0, ",")) sizes[ns++] = atoi(p);
    int maxh = 0; for (int i = 0; i < ns; i++) if (sizes[i] > maxh) maxh = sizes[i];
    /* library: always the vertex and triangle if requested; random dyadic-free cells otherwise */
    for (int tries = 0; nlib < MAXLIB && tries < 40 * MAXLIB; tries++) {
        int h = sizes[tries % ns]; if ((h == 1 || h == 3) && tries >= ns) continue;
        if (h > MAXH || h % 2 == 0) continue;
        if (make_cell(h, &lib[nlib])) nlib++; }
    if (!nlib) { fprintf(stderr, "empty library\n"); return 1; }
    nphys_max = N * maxh; W = nphys_max / 64 + 2; if (W > WMAX) { fprintf(stderr, "too large\n"); return 1; }
    memset(POW, 0, sizeof POW); for (int L = 4; L < 64 * W; L <<= 1) POW[L >> 6] |= 1ULL << (L & 63);
    fprintf(stderr, "N=%d library=%d cells (sizes %s) W=%d\n", N, nlib, argv[2], W);

    State *pop = malloc(sizeof(State) * P); double *T = malloc(sizeof(double) * P);
    for (int i = 0; i < P; i++) { random_base(&pop[i]); pop[i].E = energy(&pop[i]); T[i] = 2.0; }
    if (getenv("DUMP")) { for (int i = 0; i < P; i++) { memset(ALL,0,sizeof ALL); energy(&pop[i]); printf("E=%ld L=", pop[i].E); for (int L=0;L<64*W;L++) if (ALL[L>>6]>>(L&63)&1) printf("%d,",L); printf(" "); print_hit(&pop[i]); } return 0; }
    clock_t start = clock(); long evals = 0, best = 1L << 60, found = 0; int EPOCH = 2000;
    for (long step = 0;; step++) {
        for (int i = 0; i < P; i++) {
            State nx = pop[i]; if (!mutate(&nx)) continue;
            nx.E = energy(&nx); evals++;
            if (nx.E <= pop[i].E || ru() < exp((pop[i].E - nx.E) / T[i])) pop[i] = nx;
            T[i] = T[i] * 0.9995 + 0.0005 * 0.3;      /* cool towards 0.3, reheated on selection */
            if (pop[i].E < best) { best = pop[i].E; fprintf(stderr, "BEST E=%ld n=%d t=%.0fs evals=%ld\n", best, physical_n(&pop[i]), (double)(clock() - start) / CLOCKS_PER_SEC, evals); }
            if (pop[i].E == 0) { print_hit(&pop[i]); found++; random_base(&pop[i]); pop[i].E = energy(&pop[i]); }
        }
        if (step % EPOCH == EPOCH - 1) {      /* selection: worst half <- mutated copies of best half */
            int idx[256]; for (int i = 0; i < P; i++) idx[i] = i;
            for (int i = 0; i < P; i++) for (int j = i + 1; j < P; j++) if (pop[idx[j]].E < pop[idx[i]].E) { int x = idx[i]; idx[i] = idx[j]; idx[j] = x; }
            for (int i = P / 2; i < P; i++) { pop[idx[i]] = pop[idx[i - P / 2]]; for (int m = 0; m < 3; m++) mutate(&pop[idx[i]]);
                pop[idx[i]].E = energy(&pop[idx[i]]); T[idx[i]] = 1.0; }
        }
        double el = (double)(clock() - start) / CLOCKS_PER_SEC;
        if (el > budget) { fprintf(stderr, "DONE N=%d best=%ld evals=%ld (%.1f/s) found=%ld\n", N, best, evals, evals / el, found); break; }
    }
    return 0; }
