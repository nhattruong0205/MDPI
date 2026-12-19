/*
 * mdpi_4rules.c  --  same search as mdpi_ckpt.c, but with ALL FOUR rules:
 *     Rule 1  used value        y        must be new
 *     Rule 2  same difference   y - x    must be new  (else a rotation has 2 fixed points)
 *     Rule 3  same sum          y + x    must be new  (else a rotation has a 2-cycle)
 *     Rule 4  bad loop          every closed loop has length 1 or n-1
 *   Rule 2 is skipped for n=2 (there 2 fixed points IS the target shape 1 + (n-1)),
 *   Rule 3 is skipped for n=3 (there a 2-cycle IS the (n-1)-cycle).
 *   All output goes to results_4rules/ :
 *     progress/progress4rules_N.log   solutions/solutions4rules_N.txt
 *     ckpt4rules_N.txt                run_4rules.out (console output)
 *
 *   cc -O2 -o mdpi_4rules mdpi_4rules.c   then   ./mdpi_4rules
 *   (other range:  cc -O2 -DN_FROM=5 -DN_TO=15 -o mdpi_4rules mdpi_4rules.c)
 *
 * Goal: find pi of Z_n with pi(0)=0 such that EVERY rotation
 *       sigma_k(x) = pi(x+k) is  1 fixed point + one (n-1)-cycle.
 *
 * Files (for n=25):
 *   progress25.log   one line every LOG_SEC seconds: time, nodes, speed,
 *                    current path, rough % done
 *   ckpt25.txt       checkpoint, rewritten every LOG_SEC seconds
 *   solutions25.txt  every solution, written the moment it is found
 *                    (new main: this file is created only if a solution is found)
 *
 * Usage (original main, now commented out):
 *         ./mdpi_ckpt 25        (starts fresh, or resumes if ckpt25.txt exists)
 * Usage (new main: loops n = N_FROM .. N_TO, default 2 .. 20):
 *         cc -O2 -o mdpi_ckpt_loop mdpi_ckpt.c   then   ./mdpi_ckpt_loop
 *         (other range:  cc -O2 -DN_FROM=5 -DN_TO=15 -o mdpi_ckpt_loop mdpi_ckpt.c)
 *         An n whose progress log already says FINISHED is skipped.
 * Ctrl-C saves a checkpoint and exits; run the same command again to resume.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <signal.h>
#include <time.h>
#include <sys/stat.h> /* mkdir */

#define MAXN 64
#ifndef LOG_SEC
#define LOG_SEC 60 /* log + checkpoint interval (seconds)        */
#endif
#define EST_DEPTH 6        /* depths used for the rough %-done estimate  */
#define CHECK_MASK 0xFFFFF /* look at the clock every ~1M nodes          */

int n;
int pi[MAXN];
int used[MAXN];      /* rule 1 */
int used_diff[MAXN]; /* rule 2: difference pi(a)-a already used? */
int used_sum[MAXN];  /* rule 3: sum pi(a)+a already used?        */
int nxt[MAXN][MAXN]; /* nxt[k][p] = sigma_k(p), -1 = unknown */
long long nodes = 0, solutions = 0;

/* progress estimate: at shallow depth x we know how many values are allowed
   (cnt[x]) and which one we are on (idx[x]) */
int cnt[MAXN], idx[MAXN];

/* resume state */
int resuming = 0, rlen = 0, rpath[MAXN];

double elapsed_before = 0; /* seconds from earlier runs */
time_t t_start, t_last;
volatile sig_atomic_t stop_flag = 0;
char f_log[128], f_ckpt[128], f_sol[128];
FILE *logfp, *solf;

/* ---------------- rules ---------------- */
int loop_ok(int k, int p, int y)
{
    int len = 1, cur = y;
    while (cur != p)
    {
        cur = nxt[k][cur];
        if (cur == -1)
            return 1;
        len++;
    }
    return (len == 1 || len == n - 1); /* RULE 4 */
}

int place(int x, int y)
{
    if (used[y])
        return 0; /* RULE 1 */
    int d = ((y - x) % n + n) % n, sm = (y + x) % n;
    if (n > 2 && used_diff[d])
        return 0; /* RULE 2 */
    if (n > 3 && used_sum[sm])
        return 0; /* RULE 3 */
    for (int k = 0; k < n; k++)
    {
        int p = ((x - k) % n + n) % n;
        nxt[k][p] = y;
        if (!loop_ok(k, p, y))
        { /* RULE 4 failed: undo rotations 0..k */
            for (int j = 0; j <= k; j++)
                nxt[j][((x - j) % n + n) % n] = -1;
            return 0;
        }
    }
    pi[x] = y;
    used[y] = 1;
    used_diff[d] = 1;
    used_sum[sm] = 1;
    return 1;
}
void unplace(int x)
{
    for (int j = 0; j < n; j++)
        nxt[j][((x - j) % n + n) % n] = -1;
    used[pi[x]] = 0;
    used_diff[((pi[x] - x) % n + n) % n] = 0;
    used_sum[(pi[x] + x) % n] = 0;
    pi[x] = -1;
}

/* ---------------- logging / checkpoint ---------------- */
double elapsed(void) { return elapsed_before + difftime(time(NULL), t_start); }

double frac_done(int x)
{ /* rough: assumes a uniform tree */
    double f = 0, w = 1;
    for (int d = 1; d < x && d <= EST_DEPTH; d++)
    {
        if (cnt[d] == 0)
            break;
        f += w * idx[d] / cnt[d];
        w /= cnt[d];
    }
    return f;
}

/* checkpoint = path pi(1..x-1) of the node we are entering now.
   Everything before this path (in search order) is finished. */
void save_ckpt(int x)
{
    char tmp[80];
    snprintf(tmp, sizeof tmp, "%s.tmp", f_ckpt);
    FILE *f = fopen(tmp, "w");
    if (!f)
    {
        perror("checkpoint");
        return;
    }
    fprintf(f, "%d %lld %lld %.0f %d", n, nodes, solutions, elapsed(), x - 1);
    for (int i = 1; i < x; i++)
        fprintf(f, " %d", pi[i]);
    fprintf(f, "\n");
    fclose(f);
    rename(tmp, f_ckpt); /* atomic: never a half-written file */
}

void log_line(int x, const char *tag)
{
    double t = elapsed(), fr = frac_done(x);
    char buf[512];
    int m = 0;
    m += snprintf(buf + m, sizeof buf - m,
                  "[%s] t=%.0fh%02.0fm nodes=%lld (%.2fM/s) sols=%lld done~%.6f%% depth=%d path:",
                  tag, (double)((long)t / 3600), (double)(((long)t % 3600) / 60), nodes,
                  t > 0 ? nodes / t / 1e6 : 0.0, solutions, 100 * fr, x);
    for (int i = 1; i < x && i <= 8 && m < (int)sizeof buf - 8; i++)
        m += snprintf(buf + m, sizeof buf - m, " %d", pi[i]);
    if (x > 9)
        snprintf(buf + m, sizeof buf - m, " ...");
    printf("%s\n", buf);
    fflush(stdout);
    fprintf(logfp, "%s\n", buf);
    fflush(logfp);
}

void on_signal(int s)
{
    (void)s;
    stop_flag = 1;
}

void checkpoint_tick(int x)
{
    time_t now = time(NULL);
    if (stop_flag)
    {
        save_ckpt(x);
        log_line(x, "STOP");
        printf("Checkpoint saved to %s. Run again to resume.\n", f_ckpt);
        exit(0);
    }
    if (difftime(now, t_last) >= LOG_SEC)
    {
        t_last = now;
        save_ckpt(x);
        log_line(x, "LOG");
    }
}

/* ---------------- search ---------------- */
void fill(int x)
{
    nodes++;
    if ((nodes & CHECK_MASK) == 0 || stop_flag)
        checkpoint_tick(x);
    if (resuming && x == rlen + 1)
        resuming = 0; /* reached saved node */

    if (x == n)
    {
        solutions++;
        if (!solf)
        { /* first solution: only now create the file */
            solf = fopen(f_sol, "a");
            if (!solf)
            {
                perror(f_sol);
                exit(1);
            }
        }
        printf("SOLUTION:");
        fprintf(solf, "SOLUTION:");
        for (int i = 0; i < n; i++)
        {
            printf(" %d", pi[i]);
            fprintf(solf, " %d", pi[i]);
        }
        printf("\n");
        fprintf(solf, "\n");
        fflush(stdout);
        fflush(solf);
        return;
    }
    int y0 = (resuming && x <= rlen) ? rpath[x] : 0;

    if (x <= EST_DEPTH)
    { /* shallow: list allowed values first */
        int cand[MAXN], c = 0;
        for (int y = 0; y < n; y++)
            if (place(x, y))
            {
                cand[c++] = y;
                unplace(x);
            }
        cnt[x] = c;
        for (int i = 0; i < c; i++)
        {
            if (cand[i] < y0)
                continue;
            idx[x] = i;
            place(x, cand[i]);
            fill(x + 1);
            unplace(x);
        }
        cnt[x] = 0;
    }
    else
    {
        for (int y = y0; y < n; y++)
            if (place(x, y))
            {
                fill(x + 1);
                unplace(x);
            }
    }
}

/* ---- original main (one n from the command line), kept commented out ----
int main(int argc, char **argv) {
    n = (argc > 1) ? atoi(argv[1]) : 7;
    if (n < 4 || n > MAXN) { printf("need 4 <= n <= %d\n", MAXN); return 1; }
    snprintf(f_log, sizeof f_log, "progress%d.log", n);
    snprintf(f_ckpt, sizeof f_ckpt, "ckpt%d.txt", n);
    snprintf(f_sol, sizeof f_sol, "solutions%d.txt", n);

    for (int k = 0; k < n; k++) for (int p = 0; p < n; p++) nxt[k][p] = -1;
    for (int i = 0; i < n; i++) { pi[i] = -1; used[i] = 0; }
    pi[0] = 0; used[0] = 1;
    for (int k = 0; k < n; k++) nxt[k][((0 - k) % n + n) % n] = 0;

    // resume?
    FILE *cf = fopen(f_ckpt, "r");
    if (cf) {
        int cn; double el;
        if (fscanf(cf, "%d %lld %lld %lf %d", &cn, &nodes, &solutions, &el, &rlen) == 5 && cn == n) {
            for (int i = 1; i <= rlen; i++) fscanf(cf, "%d", &rpath[i]);
            elapsed_before = el; resuming = 1;
        } else { nodes = solutions = 0; rlen = 0; }
        fclose(cf);
    }
    logfp = fopen(f_log, "a"); solf = fopen(f_sol, "a");
    if (!logfp || !solf) { perror("open"); return 1; }
    signal(SIGINT, on_signal); signal(SIGTERM, on_signal);
    t_start = t_last = time(NULL);

    char msg[128];
    if (resuming) {
        int m = snprintf(msg, sizeof msg, "RESUME n=%d from path:", n);
        for (int i = 1; i <= rlen && m < (int)sizeof msg - 8; i++) m += snprintf(msg + m, sizeof msg - m, " %d", rpath[i]);
    } else snprintf(msg, sizeof msg, "START n=%d (all 4 rules)", n);
    printf("%s\n", msg); fprintf(logfp, "%s\n", msg); fflush(stdout); fflush(logfp);

    fill(1);

    snprintf(msg, sizeof msg, "FINISHED n=%d nodes=%lld solutions=%lld time=%.0fs",
             n, nodes, solutions, elapsed());
    printf("%s\n", msg); fprintf(logfp, "%s\n", msg);
    if (solutions == 0) { printf("No such pi  =>  t(%d) <= %d\n", n, n - 3); fprintf(logfp, "No such pi => t(%d) <= %d\n", n, n - 3); }
    fclose(logfp); fclose(solf);
    remove(f_ckpt);                    // search complete: no checkpoint needed
    return 0;
}
---- end of original main ---- */

/* ---- new main: loop over n = N_FROM .. N_TO, with log + checkpoint per n ---- */
#ifndef N_FROM
#define N_FROM 25
#endif
#ifndef N_TO
#define N_TO 25
#endif
#define OUT_DIR "results_4rules"
#define PROG_DIR OUT_DIR "/progress" /* progressN.log  go here */
#define SOL_DIR OUT_DIR "/solutions" /* solutionsN.txt go here */

/* already finished earlier?  (its progress log has a FINISHED line) */
int already_done(int N)
{
    char fn[128], line[512], tag[64];
    snprintf(fn, sizeof fn, PROG_DIR "/progress4rules_%d.log", N);
    snprintf(tag, sizeof tag, "FINISHED n=%d ", N);
    FILE *f = fopen(fn, "r");
    if (!f)
        return 0;
    int done = 0;
    while (fgets(line, sizeof line, f))
        if (strncmp(line, tag, strlen(tag)) == 0)
            done = 1;
    fclose(f);
    return done;
}

/* run the whole search for one value of n (resumes from ckptN.txt if it exists) */
void run(int N)
{
    n = N;
    snprintf(f_log, sizeof f_log, PROG_DIR "/progress4rules_%d.log", n);
    snprintf(f_ckpt, sizeof f_ckpt, OUT_DIR "/ckpt4rules_%d.txt", n);
    snprintf(f_sol, sizeof f_sol, SOL_DIR "/solutions4rules_%d.txt", n);

    if (already_done(n))
    {
        printf("===== n=%d ===== already finished (see %s), skipping\n\n", n, f_log);
        fflush(stdout);
        return;
    }

    /* reset everything left over from the previous n */
    nodes = 0;
    solutions = 0;
    resuming = 0;
    rlen = 0;
    elapsed_before = 0;
    for (int k = 0; k < MAXN; k++)
        for (int p = 0; p < MAXN; p++)
            nxt[k][p] = -1;
    for (int i = 0; i < MAXN; i++)
    {
        pi[i] = -1;
        used[i] = 0;
        used_diff[i] = 0;
        used_sum[i] = 0;
        cnt[i] = 0;
        idx[i] = 0;
        rpath[i] = 0;
    }

    /* rotate so 0 is in front: pi(0)=0 -> arrow (0-k) -> 0 in every sigma_k */
    pi[0] = 0;
    used[0] = 1;
    used_diff[0] = 1; /* pi(0)-0 = 0 */
    used_sum[0] = 1;  /* pi(0)+0 = 0 */
    for (int k = 0; k < n; k++)
        nxt[k][((0 - k) % n + n) % n] = 0;

    /* resume? */
    FILE *cf = fopen(f_ckpt, "r");
    if (cf)
    {
        int cn;
        double el;
        if (fscanf(cf, "%d %lld %lld %lf %d", &cn, &nodes, &solutions, &el, &rlen) == 5 && cn == n)
        {
            for (int i = 1; i <= rlen; i++)
                if (fscanf(cf, "%d", &rpath[i]) != 1)
                    rpath[i] = 0;
            elapsed_before = el;
            resuming = 1;
        }
        else
        {
            nodes = solutions = 0;
            rlen = 0;
        }
        fclose(cf);
    }
    logfp = fopen(f_log, "a");
    solf = NULL; /* solutions file is created only if a solution is found */
    if (!logfp)
    {
        perror("open");
        exit(1);
    }
    t_start = t_last = time(NULL);

    char msg[128];
    printf("===== n=%d =====\n", n);
    if (resuming)
    {
        int m = snprintf(msg, sizeof msg, "RESUME n=%d from path:", n);
        for (int i = 1; i <= rlen && m < (int)sizeof msg - 8; i++)
            m += snprintf(msg + m, sizeof msg - m, " %d", rpath[i]);
    }
    else
        snprintf(msg, sizeof msg, "START n=%d (all 4 rules)", n);
    printf("%s\n", msg);
    fprintf(logfp, "%s\n", msg);
    fflush(stdout);
    fflush(logfp);

    fill(1);

    snprintf(msg, sizeof msg, "FINISHED n=%d nodes=%lld solutions=%lld time=%.0fs",
             n, nodes, solutions, elapsed());
    printf("%s\n", msg);
    fprintf(logfp, "%s\n", msg);
    if (solutions == 0)
    {
        printf("No such pi  =>  t(%d) <= %d\n", n, n - 3);
        fprintf(logfp, "No such pi => t(%d) <= %d\n", n, n - 3);
    }
    printf("\n");
    fflush(stdout);
    fclose(logfp);
    if (solf)
    {
        fclose(solf);
        solf = NULL;
    }
    remove(f_ckpt); /* this n is complete: no checkpoint needed */
}

int main(void)
{
    mkdir(OUT_DIR, 0755);
    mkdir(PROG_DIR, 0755); /* create the folders if missing (fine if they exist) */
    mkdir(SOL_DIR, 0755);
    signal(SIGINT, on_signal);
    signal(SIGTERM, on_signal);
    for (int N = N_FROM; N <= N_TO; N++)
        run(N);
    return 0;
}
