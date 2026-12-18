/*
 * mdpi_split.c  --  same search as mdpi.c (ONLY rule 1 + rule 4), split into jobs.
 *
 * A job fixes pi(1)=a and pi(2)=b, then searches the rest exactly like mdpi.c.
 * Running every job (a,b) covers the whole search tree of mdpi.c.
 *
 * Usage:  cc -O2 -o mdpi_split mdpi_split.c
 *         ./mdpi_split n a b      -> one job
 *         ./mdpi_split n list     -> print all jobs "a b" that survive rules 1+4
 */
#include <stdio.h>
#include <stdlib.h>

#define MAXN 64
int n;
int pi[MAXN];
int used[MAXN];            /* rule 1 */
int nxt[MAXN][MAXN];       /* nxt[k][p] = sigma_k(p), -1 = unknown */
long long nodes = 0, solutions = 0;

int loop_ok(int k, int p, int y) {
    int len = 1, cur = y;
    while (cur != p) {
        cur = nxt[k][cur];
        if (cur == -1) return 1;
        len++;
    }
    return (len == 1 || len == n - 1); /* RULE 4 */
}

/* place pi(x)=y with rules 1 and 4; return 1 if allowed (arrows kept) */
int place(int x, int y) {
    if (used[y]) return 0;             /* RULE 1 */
    int k;
    for (k = 0; k < n; k++) {
        int p = ((x - k) % n + n) % n;
        nxt[k][p] = y;
        if (!loop_ok(k, p, y)) { k++; for (int j = 0; j < k; j++) nxt[j][((x - j) % n + n) % n] = -1; return 0; }
    }
    pi[x] = y; used[y] = 1;
    return 1;
}
void unplace(int x) {
    for (int j = 0; j < n; j++) nxt[j][((x - j) % n + n) % n] = -1;
    used[pi[x]] = 0; pi[x] = -1;
}

void fill(int x) {
    nodes++;
    if (x == n) {
        solutions++;
        printf("SOLUTION:");
        for (int i = 0; i < n; i++) printf(" %d", pi[i]);
        printf("\n"); fflush(stdout);
        return;
    }
    for (int y = 0; y < n; y++) {
        if (place(x, y)) { fill(x + 1); unplace(x); }
    }
}

int main(int argc, char **argv) {
    if (argc < 3) { printf("usage: %s n a b | %s n list\n", argv[0], argv[0]); return 1; }
    n = atoi(argv[1]);
    if (n < 4 || n > MAXN) { printf("need 4 <= n <= %d\n", MAXN); return 1; }
    for (int k = 0; k < n; k++) for (int p = 0; p < n; p++) nxt[k][p] = -1;
    for (int i = 0; i < n; i++) { pi[i] = -1; used[i] = 0; }
    pi[0] = 0; used[0] = 1;
    for (int k = 0; k < n; k++) nxt[k][((0 - k) % n + n) % n] = 0;

    if (argv[2][0] == 'l') {           /* list surviving (a,b) prefixes */
        for (int a = 0; a < n; a++) if (place(1, a)) {
            for (int b = 0; b < n; b++) if (place(2, b)) { printf("%d %d\n", a, b); unplace(2); }
            unplace(1);
        }
        return 0;
    }
    int a = atoi(argv[2]), b = atoi(argv[3]);
    if (place(1, a) && place(2, b)) fill(3);
    printf("n=%d job=(%d,%d) nodes=%lld solutions=%lld DONE\n", n, a, b, nodes, solutions);
    return 0;
}
