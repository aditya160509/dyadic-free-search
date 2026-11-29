/* Pass 32: independent verifier for n <= 62. For each graph6 line, report degree-2 count
   and which of 4, 8, 16, 32 occur as cycle lengths (plain bounded DFS, no pruning tricks). */
#include <stdio.h>
#include <string.h>
static int n, deg[64], adj[64][3], s0, on[64]; static unsigned hit;
static void dfs(int v, int len) {
    if (hit == 0xF) return;
    for (int i = 0; i < deg[v]; i++) { int w = adj[v][i];
        if (w == s0 && len >= 2) { int L = len + 1; if (L == 4) hit |= 1; if (L == 8) hit |= 2; if (L == 16) hit |= 4; if (L == 32) hit |= 8; continue; }
        if (w < s0 || on[w] || len >= 31) continue;
        on[w] = 1; dfs(w, len + 1); on[w] = 0; }
}
int main(void) { char line[512];
    while (fgets(line, sizeof line, stdin)) {
        n = line[0] - 63; int k = 0, x = 0; memset(deg, 0, sizeof deg);
        for (int j = 1; j < n; j++) for (int i = 0; i < j; i++) {
            if (k % 6 == 0) x = line[1 + k / 6] - 63;
            if ((x >> (5 - k % 6)) & 1) { adj[i][deg[i]++] = j; adj[j][deg[j]++] = i; } k++; }
        hit = 0; memset(on, 0, sizeof on);
        for (s0 = 0; s0 < n; s0++) { on[s0] = 1; dfs(s0, 0); on[s0] = 0; }
        int d2 = 0; for (int i = 0; i < n; i++) d2 += deg[i] == 2;
        printf("n=%d def=%d C4=%d C8=%d C16=%d C32=%d\n", n, d2, hit & 1, !!(hit & 2), !!(hit & 4), !!(hit & 8)); }
    return 0; }
