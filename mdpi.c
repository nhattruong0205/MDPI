/*
 * rule4.c  --  search using ONLY rule 4 (plus rule 1, so pi is a permutation).
 *
 * Goal: find pi of Z_n with pi(0)=0 such that EVERY rotation
 *       sigma_k(x) = pi(x+k) is  1 fixed point + one (n-1)-cycle.
 *
 * Rule 4: when we set pi(x)=y, every rotation sigma_k gets a new arrow
 *         (x-k) -> y.  If that arrow closes a loop, the loop's length
 *         must be 1 or n-1. Otherwise: stop, this branch is dead.
 *
 * Usage:  cc -O2 -o rule4 rule4.c   then   ./rule4 7   (original main, commented out)
 * Usage:  cc -O2 -o mdpi mdpi.c     then   ./mdpi      (new main: runs n = 5 .. 15)
 */
#include <stdio.h>
#include <stdlib.h>

#define MAXN 64
int n;
int pi[MAXN];        /* pi[x] = value at position x, -1 = empty */
int used[MAXN];      /* rule 1: value already used?            */
int nxt[MAXN][MAXN]; /* nxt[k][p] = sigma_k(p), -1 = unknown   */
long long nodes = 0, solutions = 0;

/* Rule 4 check for one rotation k, after adding arrow p -> y.
   Walk forward from y. If we come back to p, a loop closed: check length. */
int loop_ok(int k, int p, int y)
{
    int len = 1, cur = y;
    while (cur != p)
    {
        cur = nxt[k][cur];
        if (cur == -1)
            return 1; /* no loop closed yet -> fine */
        len++;
    }
    return (len == 1 || len == n - 1); /* RULE 4 */
}

void fill(int x)
{
    nodes++;
    if (x == n)
    { /* all positions filled: solution */
        solutions++;
        printf("SOLUTION:");
        for (int i = 0; i < n; i++)
            printf(" %d", pi[i]);
        printf("\n");
        return;
    }
    for (int y = 0; y < n; y++)
    {
        if (used[y])
            continue; /* RULE 1 */
        /* add arrow (x-k) -> y in every rotation k, checking rule 4 */
        int k, ok = 1;
        for (k = 0; k < n; k++)
        {
            int p = ((x - k) % n + n) % n;
            nxt[k][p] = y;
            if (!loop_ok(k, p, y))
            {
                ok = 0;
                k++;
                break;
            }
        }
        if (ok)
        {
            pi[x] = y;
            used[y] = 1;
            fill(x + 1);
            used[y] = 0;
            pi[x] = -1;
        }
        /* undo the arrows we added (rotations 0 .. k-1) */
        for (int j = 0; j < k; j++)
            nxt[j][((x - j) % n + n) % n] = -1;
    }
}

/* ---- original main (one n from the command line), kept commented out ----
int main(int argc, char **argv) {
    n = (argc > 1) ? atoi(argv[1]) : 7;
    if (n < 3 || n > MAXN) { printf("need 3 <= n <= %d\n", MAXN); return 1; }
    for (int k = 0; k < n; k++) for (int p = 0; p < n; p++) nxt[k][p] = -1;
    for (int i = 0; i < n; i++) { pi[i] = -1; used[i] = 0; }

    // rotate so 0 is in front: pi(0)=0 -> arrow (0-k) -> 0 in every sigma_k
    pi[0] = 0; used[0] = 1;
    for (int k = 0; k < n; k++) nxt[k][((0 - k) % n + n) % n] = 0;

    fill(1);
    printf("n=%d  nodes=%lld  solutions=%lld\n", n, nodes, solutions);
    if (solutions == 0) printf("No such pi  =>  t(%d) <= %d\n", n, n - 3);
    return 0;
}
---- end of original main ---- */

/* ---- new main: loop over n = 5 .. 15 ---- */

/* run the whole search for one value of n */
void run(int N)
{
    n = N;
    nodes = 0;
    solutions = 0;
    for (int k = 0; k < MAXN; k++)
        for (int p = 0; p < MAXN; p++)
            nxt[k][p] = -1;
    for (int i = 0; i < MAXN; i++)
    {
        pi[i] = -1;
        used[i] = 0;
    }

    /* rotate so 0 is in front: pi(0)=0 -> arrow (0-k) -> 0 in every sigma_k */
    pi[0] = 0;
    used[0] = 1;
    for (int k = 0; k < n; k++)
        nxt[k][((0 - k) % n + n) % n] = 0;

    printf("===== n=%d =====\n", n);
    fill(1);
    printf("n=%d  nodes=%lld  solutions=%lld\n", n, nodes, solutions);
    if (solutions == 0)
        printf("No such pi  =>  t(%d) <= %d\n", n, n - 3);
    printf("\n");
    fflush(stdout);
}

int main(void)
{
    for (int N = 2; N <= 20; N++)
        run(N);
    return 0;
}
