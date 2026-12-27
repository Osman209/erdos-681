/* e681_census.c -- exact count of the exceptions of Erdos Problem 681 in a range.

   An integer n is an exception (for the exponent d) when no k >= 1 has n+k composite and
   p(n+k) > k^d, where p(m) is the least prime factor of m.  If n+1 is composite, k = 1 works,
   so only n = q-1 with q prime can be exceptions.  For such n (n even), an even k gives n+k even
   with p(n+k) = 2 <= k^d, so only odd k >= 3 can be witnesses; and a witness needs
   k^d < p(n+k) <= sqrt(n+k), so k^(2d) < n+k.

   Method: a segmented least-prime-factor sieve over the odd numbers (primes up to
   sqrt(B + margin)), split over threads with OpenMP.  For every prime q in [A, B) it scans the
   odd k = 3, 5, ... with k^(2d) < q-1+k and stops at the first witness; a prime q with no
   witness is an exception (n = q-1).

   Build:  gcc -O3 -march=native -fopenmp -o e681_census e681_census.c -lm
           (on Windows the same line works with MinGW-w64 gcc, e.g. WinLibs or MSYS2, in PowerShell)
   Run:    OMP_NUM_THREADS=8 ./e681_census A B [d] [outfile]
           e.g. OMP_NUM_THREADS=8 ./e681_census 1000000000000 10000000000000 2 census_1e12_1e13.txt
   Output: the outfile gets the command line, one BLOCK line per tenth of the range
           (primes, exceptions, rate), one EXC line per exception (q and n = q-1), and a RESULT
           line; the RESULT line and the timing also go to stdout.  Progress goes to stderr.
   Self-test: ./e681_census --selftest   (compares with a direct check on a small range)
*/
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>
#ifdef _OPENMP
#include <omp.h>
#endif

typedef uint64_t u64;
typedef uint32_t u32;

static u32 *P; static size_t NP;          /* odd primes up to the sieving limit */

static void small_primes(u64 lim) {
    char *c = calloc(lim + 1, 1);
    NP = 0; P = malloc(sizeof(u32) * (size_t)(lim / 2 + 10));
    for (u64 i = 3; i <= lim; i += 2) {
        if (c[i]) continue;
        P[NP++] = (u32)i;
        for (u64 j = i * i; j <= lim; j += 2 * i) c[j] = 1;
    }
    free(c);
}

static u64 ipow(u64 b, int e) { u64 r = 1; while (e--) r *= b; return r; }

static u64 isqrt64(u64 x) { u64 r = (u64)sqrt((double)x); while (r * r > x) r--; while ((r + 1) * (r + 1) <= x) r++; return r; }

/* direct check of one n (slow, for the self-test): is n an exception? */
static int is_prime_slow(u64 m) { if (m < 2) return 0; if (m % 2 == 0) return m == 2; for (u64 f = 3; f * f <= m; f += 2) if (m % f == 0) return 0; return 1; }
static u64 lpf_slow(u64 m) { if (m % 2 == 0) return 2; for (u64 f = 3; f * f <= m; f += 2) if (m % f == 0) return f; return m; }
static int exception_slow(u64 n, int d) {
    /* every k, odd or even; a witness needs k^d < p(m) <= sqrt(m), so k^(2d) < m = n+k */
    for (u64 k = 1; ipow(k, 2 * d) < n + k; k++) {
        u64 m = n + k;
        if (is_prime_slow(m)) continue;
        if (lpf_slow(m) > ipow(k, d)) return 0;
    }
    return 1;
}

typedef struct { u64 *q; size_t n, cap; } vec;
static void push(vec *v, u64 x) { if (v->n == v->cap) { v->cap = v->cap ? 2 * v->cap : 1024; v->q = realloc(v->q, v->cap * sizeof(u64)); } v->q[v->n++] = x; }
static int cmpu64(const void *a, const void *b) { u64 x = *(const u64 *)a, y = *(const u64 *)b; return x < y ? -1 : x > y; }

/* census of [A, B): returns exceptions in *ex, counts per block in bp/be (NB blocks) */
#define NB 10
static void census(u64 A, u64 B, int d, vec *ex, u64 *bp, u64 *be, int verbose) {
    if (A < 5) A = 5;
    if (A % 2 == 0) A++;
    u64 Kmax = (u64)pow(2.0 * (double)B, 1.0 / (2 * d)) + 3;        /* k^(2d) < n+k <= 2B */
    u64 lim = isqrt64(B + 2 * Kmax + 2) + 1;
    small_primes(lim);
    const u64 S = 1ULL << 22;                 /* odd numbers per segment */
    const u64 T = Kmax / 2 + 2;              /* look-ahead, in odd numbers */
    u64 nseg = (B - A + 2 * S - 1) / (2 * S);
    for (int b = 0; b < NB; b++) bp[b] = be[b] = 0;
    double blk = (double)(B - A) / NB;
    long done = 0; time_t t0 = time(NULL);
    #pragma omp parallel
    {
        u32 *L = malloc(sizeof(u32) * (S + T));
        vec loc = {0}; u64 lp[NB] = {0}, le[NB] = {0};
        #pragma omp for schedule(dynamic, 1)
        for (long long s = 0; s < (long long)nseg; s++) {   /* signed index: older OpenMP needs it */
            u64 lo = A + 2 * S * (u64)s;                    /* odd */
            u64 hi = lo + 2 * (S + T);                 /* values sieved: lo, lo+2, ..., < hi */
            memset(L, 0, sizeof(u32) * (S + T));
            for (size_t j = 0; j < NP; j++) {
                u64 p = P[j];
                if (p * p >= hi) break;
                u64 st = p * p;
                if (st < lo) { st = ((lo + p - 1) / p) * p; if (st % 2 == 0) st += p; }
                for (u64 i = (st - lo) / 2; i < S + T; i += p) if (!L[i]) L[i] = (u32)p;
            }
            for (u64 i = 0; i < S; i++) {
                u64 q = lo + 2 * i;
                if (q >= B) break;
                if (L[i]) continue;                    /* composite */
                int b = (int)((double)(q - A) / blk); if (b >= NB) b = NB - 1;
                lp[b]++;
                int witness = 0;
                for (u64 k = 3; ipow(k, 2 * d) < q - 1 + k; k += 2) {
                    u32 l = L[i + (k - 1) / 2];
                    if (l && (u64)l > ipow(k, d)) { witness = 1; break; }
                }
                if (!witness) { le[b]++; push(&loc, q); }
            }
            if (verbose) {
                #pragma omp atomic
                done++;
                if (done % 64 == 0) {
                    #pragma omp critical
                    fprintf(stderr, "\r%ld / %llu segments, %ld s", done, (unsigned long long)nseg, (long)(time(NULL) - t0));
                }
            }
        }
        #pragma omp critical
        {
            for (int b = 0; b < NB; b++) { bp[b] += lp[b]; be[b] += le[b]; }
            for (size_t i = 0; i < loc.n; i++) push(ex, loc.q[i]);
        }
        free(loc.q); free(L);
    }
    if (verbose) fprintf(stderr, "\n");
    qsort(ex->q, ex->n, sizeof(u64), cmpu64);
    free(P);
}

static int selftest(void) {
    int bad = 0;
    for (int d = 1; d <= 3; d++) {
        u64 A = 5, B = 2000000;
        vec ex = {0}; u64 bp[NB], be[NB];
        census(A, B, d, &ex, bp, be, 0);
        size_t j = 0; u64 cnt = 0;
        for (u64 q = A; q < B; q++) {
            if (!is_prime_slow(q)) continue;
            if (exception_slow(q - 1, d)) {
                cnt++;
                if (j >= ex.n || ex.q[j] != q) { if (bad < 10) printf("FAIL d=%d q=%llu\n", d, (unsigned long long)q); bad++; }
                else j++;
            }
        }
        if (j != ex.n) { printf("FAIL d=%d extra exceptions in the sieve: %zu vs %llu\n", d, ex.n, (unsigned long long)cnt); bad++; }
        printf("RESULT selftest d=%d range [5,2e6): sieve %zu exceptions, direct %llu\n", d, ex.n, (unsigned long long)cnt);
        free(ex.q);
    }
    printf(bad ? "FAIL selftest\n" : "RESULT selftest passed\n");
    return bad != 0;
}

int main(int argc, char **argv) {
    if (argc >= 2 && !strcmp(argv[1], "--selftest")) return selftest();
    if (argc < 3) { fprintf(stderr, "usage: %s A B [d] [outfile]  |  %s --selftest\n", argv[0], argv[0]); return 1; }
    u64 A = strtoull(argv[1], 0, 10), B = strtoull(argv[2], 0, 10);
    int d = argc > 3 ? atoi(argv[3]) : 2;
    const char *out = argc > 4 ? argv[4] : "e681_census_out.txt";
    int nth = 1;
#ifdef _OPENMP
    nth = omp_get_max_threads();
#endif
    double t0 = (double)clock(); time_t w0 = time(NULL);
    vec ex = {0}; u64 bp[NB], be[NB];
    census(A, B, d, &ex, bp, be, 1);
    long wall = (long)(time(NULL) - w0); (void)t0;
    FILE *f = fopen(out, "w");
    fprintf(f, "# e681_census A=%llu B=%llu d=%d threads=%d wall=%lds\n", (unsigned long long)A, (unsigned long long)B, d, nth, wall);
    fprintf(f, "# BLOCK lo hi primes exceptions rate\n");
    double blk = (double)(B - A) / NB; u64 tp = 0;
    for (int b = 0; b < NB; b++) {
        u64 lo = A + (u64)(b * blk), hi = (b == NB - 1) ? B : A + (u64)((b + 1) * blk);
        fprintf(f, "BLOCK %llu %llu %llu %llu %.6e\n", (unsigned long long)lo, (unsigned long long)hi, (unsigned long long)bp[b], (unsigned long long)be[b], bp[b] ? (double)be[b] / bp[b] : 0.0);
        tp += bp[b];
    }
    for (size_t i = 0; i < ex.n; i++) fprintf(f, "EXC %llu %llu\n", (unsigned long long)ex.q[i], (unsigned long long)(ex.q[i] - 1));
    char res[256];
    snprintf(res, sizeof res, "RESULT range [%llu,%llu) d=%d primes=%llu exceptions=%zu largest_q=%llu wall=%lds threads=%d",
             (unsigned long long)A, (unsigned long long)B, d, (unsigned long long)tp, ex.n, ex.n ? (unsigned long long)ex.q[ex.n - 1] : 0ULL, wall, nth);
    fprintf(f, "%s\n", res); fclose(f);
    printf("%s\n", res);
    return 0;
}

/* Runs of this file (26 Dec 2026, cloud container, 2 cores; output verbatim):
   ./e681_census --selftest
     RESULT selftest d=1 range [5,2e6): sieve 88 exceptions, direct 88
     RESULT selftest d=2 range [5,2e6): sieve 51883 exceptions, direct 51883
     RESULT selftest d=3 range [5,2e6): sieve 116259 exceptions, direct 116259
     RESULT selftest passed
   OMP_NUM_THREADS=2 ./e681_census 914477596000 914477598000 2 t1.txt
     RESULT range [914477596000,914477598000) d=2 primes=65 exceptions=2 largest_q=914477596943 wall=0s threads=2
     EXC 914477596897 914477596896
     EXC 914477596943 914477596942
   OMP_NUM_THREADS=2 ./e681_census 1000295861000 1000295862000 2 t2.txt
     RESULT range [1000295861000,1000295862000) d=2 primes=33 exceptions=1 largest_q=1000295861449 wall=0s threads=2
     EXC 1000295861449 1000295861448
   OMP_NUM_THREADS=2 ./e681_census 1000000000 10000000000 2 census_1e9_1e10.txt
     RESULT range [1000000000,10000000000) d=2 primes=404204977 exceptions=2746218 largest_q=9999996871 wall=32s threads=2
     (decade rate 2746218/404204977 = 0.00679; the September 2026 run gave 0.00679 and the same largest q)
   Run on the author's Windows machine (MinGW-w64 gcc 14.2, 18 threads), 26 Dec 2026, output verbatim:
   .\e681_census.exe 10000000000 100000000000 2 census_1e10_1e11.txt
     RESULT range [10000000000,100000000000) d=2 primes=3663002302 exceptions=2605262 largest_q=99999696151 wall=171s threads=18
     (the offset model of 24 Dec 2026 predicted about 2.7e6 for this decade)
   Same machine, 26 Dec 2026, nine runs census_<i>e12.txt for i = 1..9 (18 threads), output verbatim:
     RESULT range [1000000000000,2000000000000) d=2 primes=35693984121 exceptions=53725 largest_q=1999898068667 wall=1874s threads=18
     RESULT range [2000000000000,3000000000000) d=2 primes=35038402564 exceptions=13987 largest_q=2999930841673 wall=1723s threads=18
     RESULT range [3000000000000,4000000000000) d=2 primes=34625909423 exceptions=5476 largest_q=3999139418389 wall=1992s threads=18
     RESULT range [4000000000000,5000000000000) d=2 primes=34325453523 exceptions=2613 largest_q=4999610241589 wall=2076s threads=18
     RESULT range [5000000000000,6000000000000) d=2 primes=34089765390 exceptions=1485 largest_q=5998653926911 wall=1860s threads=18
     RESULT range [6000000000000,7000000000000) d=2 primes=33896261765 exceptions=878 largest_q=6999149256061 wall=1814s threads=18
     RESULT range [7000000000000,8000000000000) d=2 primes=33732382007 exceptions=514 largest_q=7997643000337 wall=1792s threads=18
     RESULT range [8000000000000,9000000000000) d=2 primes=33590283297 exceptions=409 largest_q=8998057126897 wall=1799s threads=18
     RESULT range [9000000000000,10000000000000) d=2 primes=33465182731 exceptions=286 largest_q=9988397526047 wall=1815s threads=18
     (total for [1e12,1e13): 79373 exceptions among 308457624821 primes; the offset model of 24 Dec 2026
      predicted about 9.9e4 for this decade, a number kept without its script in this package)
   Same machine, 27 Dec 2026, ten runs census_<i>e12.txt for i = 10..19 (18 threads), output verbatim:
     RESULT range [10000000000000,11000000000000) d=2 primes=33353349498 exceptions=197 largest_q=10990463005429 wall=2040s threads=18
     RESULT range [11000000000000,12000000000000) d=2 primes=33252408445 exceptions=117 largest_q=11998208741731 wall=1924s threads=18
     RESULT range [12000000000000,13000000000000) d=2 primes=33160315829 exceptions=99 largest_q=12998973802939 wall=1860s threads=18
     RESULT range [13000000000000,14000000000000) d=2 primes=33075934249 exceptions=64 largest_q=13980750825091 wall=1862s threads=18
     RESULT range [14000000000000,15000000000000) d=2 primes=32997926272 exceptions=57 largest_q=14987546675581 wall=1808s threads=18
     RESULT range [15000000000000,16000000000000) d=2 primes=32925345549 exceptions=64 largest_q=15992522543071 wall=1784s threads=18
     RESULT range [16000000000000,17000000000000) d=2 primes=32857801337 exceptions=29 largest_q=16951003159973 wall=1798s threads=18
     RESULT range [17000000000000,18000000000000) d=2 primes=32794327530 exceptions=30 largest_q=17955612221431 wall=1805s threads=18
     RESULT range [18000000000000,19000000000000) d=2 primes=32734665500 exceptions=21 largest_q=18915692300023 wall=1825s threads=18
     RESULT range [19000000000000,20000000000000) d=2 primes=32678298223 exceptions=23 largest_q=19996062097909 wall=1998s threads=18
     (total for [1e13,2e13): 701 exceptions; e681_model.c predicted 844, measured/model 0.830)
*/
