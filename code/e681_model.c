/* e681_model.c -- the offset model for the exceptions of Erdos Problem 681 (d = 2), rebuilt.

   For a prime q, put n = q-1. Only odd k >= 3 can be witnesses (k = 1 gives the prime q, even k give
   even n+k). For m = n+k, a witness needs m composite with p(m) > z = k^2, and that needs z < sqrt(m).
   The model takes the classes of q modulo the primes p <= 47 exactly (from the sampled q) and treats
   the rest as random:
     - if some p <= min(47, z) divides m, the offset is closed (no witness);
     - if z < 47 (k = 3, 5) and some p in (z, 47] divides m, m is composite with p(m) > z: a witness;
     - otherwise the chance w_k that m is a witness is
           w_k = (chance that m is z-rough) - (chance that m is prime),
       both given q prime and given that m has no prime factor <= 47:
           rough = e^gamma * omega(u) * prod_{47<p<=z, p not dividing k-1} (1 - 1/(p-1)),  u = log m / log z,
           prime = S(k-1) / (log m * prod_{2<p<=47, p not dividing k-1} (1 - 1/(p-1))),
       with S(h) = 2 C_2 prod_{p | h, p > 2} (p-1)/(p-2) the Hardy-Littlewood constant of the pair (q, q+h),
       omega Buchstab's function (computed here from its delay equation), clamped at 0.
   The offsets are taken as independent: fail(q) = prod_k (1 - w_k) over the open offsets.
   The predicted number of exceptions in [a, b) is (number of primes in [a, b)) * mean of fail(q)
   over primes q sampled uniformly in [a, b) (each sample: a uniform x, then the next prime).

   Build: gcc -O3 -march=native -o e681_model e681_model.c -lm
   Run:   ./e681_model a b samples seed      (prints mean fail, its standard error, and the share of the
                                              mean carried by the top 1% of samples)
*/
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef uint64_t u64; typedef unsigned __int128 u128;

static u64 mulmod(u64 a, u64 b, u64 m) { return (u64)((u128)a * b % m); }
static u64 powmod(u64 a, u64 e, u64 m) { u64 r = 1; a %= m; while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; } return r; }
static int isprime(u64 n) {
    if (n < 2) return 0;
    static const u64 sp[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    for (int i = 0; i < 12; i++) { if (n % sp[i] == 0) return n == sp[i]; }
    u64 d = n - 1; int s = 0; while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) {
        u64 x = powmod(sp[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int ok = 0; for (int r = 1; r < s; r++) { x = mulmod(x, x, n); if (x == n - 1) { ok = 1; break; } }
        if (!ok) return 0;
    }
    return 1;
}
static u64 sm = 88172645463325252ULL;
static u64 rnd(void) { u64 z = (sm += 0x9E3779B97F4A7C15ULL); z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31); }

/* Buchstab omega on a grid */
#define OM_H 1e-4
#define OM_MAX 40.0
static double *OM; static int OMN;
static void build_omega(void) {
    OMN = (int)(OM_MAX / OM_H) + 2; OM = malloc(sizeof(double) * OMN);
    for (int i = 0; i < OMN; i++) { double u = i * OM_H; OM[i] = (u >= 1.0 && u <= 2.0) ? 1.0 / u : 0.0; }
    int i2 = (int)llround(2.0 / OM_H), i1 = (int)llround(1.0 / OM_H);
    double acc = 1.0;                                        /* u*omega(u) at u = 2 */
    for (int i = i2 + 1; i < OMN; i++) {
        acc += 0.5 * OM_H * (OM[i - 1 - i1] + OM[i - i1]);   /* integral of omega(t-1) */
        OM[i] = acc / (i * OM_H);
    }
}
static double omega(double u) {
    if (u < 1) return 0; if (u >= OM_MAX - 1) return exp(-0.5772156649015329);
    double x = u / OM_H; int i = (int)x; double f = x - i; return OM[i] * (1 - f) + OM[i + 1] * f;
}

static int *PR; static int NPR;
static void sieve(int lim) {
    char *c = calloc(lim + 1, 1); PR = malloc(sizeof(int) * (lim / 2 + 10)); NPR = 0;
    for (int i = 2; i <= lim; i++) { if (c[i]) continue; PR[NPR++] = i; for (long j = (long)i * i; j <= lim; j += i) c[j] = 1; }
    free(c);
}
static const int SMALLP[] = {2,3,5,7,11,13,17,19,23,29,31,37,41,43,47}; static const int NS = 15;

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: %s a b samples seed\n", argv[0]); return 1; }
    u64 a = strtoull(argv[1], 0, 10), b = strtoull(argv[2], 0, 10); long N = atol(argv[3]); sm ^= strtoull(argv[4], 0, 10);
    build_omega();
    double eg = exp(0.5772156649015329), C2 = 0.6601618158468696;
    int Kmax = (int)pow(2.0 * (double)b, 0.25) + 3; if (Kmax % 2 == 0) Kmax++;
    long zmax = (long)Kmax * Kmax; sieve((int)zmax + 1);
    /* log prefix of prod_{47<p<=z} (1 - 1/(p-1)) over the prime list */
    double *lpre = malloc(sizeof(double) * (NPR + 1)); lpre[0] = 0;
    for (int i = 0; i < NPR; i++) lpre[i + 1] = lpre[i] + (PR[i] > 47 ? log1p(-1.0 / (PR[i] - 1)) : 0.0);
    /* per odd k: logF (rough product, corrected for p | k-1), S(k-1), D47 */
    double *logF = calloc(Kmax + 1, sizeof(double)), *Sk = calloc(Kmax + 1, sizeof(double)), *D47 = calloc(Kmax + 1, sizeof(double));
    for (int k = 3; k <= Kmax; k += 2) {
        long z = (long)k * k;
        int lo = 0, hi = NPR; while (lo < hi) { int mid = (lo + hi) / 2; if (PR[mid] <= z) lo = mid + 1; else hi = mid; }
        double lf = lpre[lo];
        int h = k - 1, hh = h; double S = 2 * C2;
        for (int i = 0; i < NPR && (long)PR[i] * PR[i] <= hh; i++) {
            int p = PR[i]; if (hh % p) continue; while (hh % p == 0) hh /= p;
            if (p > 2) S *= (double)(p - 1) / (p - 2);
            if (p > 47 && p <= z) lf -= log1p(-1.0 / (p - 1));
        }
        if (hh > 1) { int p = hh; if (p > 2) S *= (double)(p - 1) / (p - 2); if (p > 47 && p <= z) lf -= log1p(-1.0 / (p - 1)); }
        double d = 1; for (int j = 1; j < NS; j++) if (h % SMALLP[j]) d *= 1.0 - 1.0 / (SMALLP[j] - 1);
        logF[k] = lf; Sk[k] = S; D47[k] = d;
    }
    double *vals = malloc(sizeof(double) * N); double sum = 0, sum2 = 0;
    for (long t = 0; t < N; t++) {
        u64 x = a + rnd() % (b - a); if (!(x & 1)) x++;
        while (!isprime(x)) x += 2;
        u64 q = x; double lq = log((double)q);
        int r[NS]; for (int j = 0; j < NS; j++) r[j] = (int)(q % SMALLP[j]);
        double fail = 1;
        for (int k = 3; (double)k * k * k * k < (double)q; k += 2) {
            long z = (long)k * k; int closed = 0, bigdiv = 0;
            for (int j = 1; j < NS; j++) {
                int p = SMALLP[j];
                if ((r[j] - 1 + k) % p == 0) { if (p <= z) { closed = 1; break; } else bigdiv = 1; }
            }
            if (closed) continue;
            if (bigdiv) { fail = 0; break; }                 /* only possible for k = 3, 5 */
            double prime = Sk[k] / (lq * D47[k]), w;
            if (z < 47) w = 1 - prime;
            else { double u = lq / log((double)z); w = eg * omega(u) * exp(logF[k]) - prime; }
            if (w < 0) w = 0; if (w > 1) w = 1;
            fail *= 1 - w;
            if (fail < 1e-300) { fail = 0; break; }
        }
        vals[t] = fail; sum += fail; sum2 += fail * fail;
    }
    double mean = sum / N, se = sqrt((sum2 / N - mean * mean) / N);
    /* share of the mean carried by the top 1% of samples */
    int cmp(const void *x, const void *y);
    qsort(vals, N, sizeof(double), cmp);
    double top = 0; long ntop = N / 100; for (long t = N - ntop; t < N; t++) top += vals[t];
    printf("RESULT [%llu,%llu) samples=%ld mean_fail=%.4e se=%.2e top1pct_share=%.3f omega(2.5)=%.5f omega(30)=%.5f\n",
           (unsigned long long)a, (unsigned long long)b, N, mean, se, sum > 0 ? top / sum : 0.0, omega(2.5), omega(30));
    return 0;
}
int cmp(const void *x, const void *y) { double u = *(const double *)x, v = *(const double *)y; return u < v ? -1 : u > v; }

/* Runs of this file (26 Dec 2026, cloud container; RESULT lines verbatim, omega columns dropped):
   [1e9,1e10)   samples=200000 mean_fail=6.4064e-03 se=1.90e-05     measured rate 0.006794 -> measured/model 1.061
   [1e10,1e11)  samples=200000 mean_fail=6.7847e-04 se=2.65e-06     measured rate 7.112e-04 -> 1.048
   blocks of 1e12 (seed 10+i, 200000 samples): mean_fail
     [1,2)e12 1.6227e-06  [2,3) 4.3566e-07  [3,4) 1.7675e-07  [4,5) 8.7313e-08  [5,6) 4.8509e-08
     [6,7) 2.9486e-08  [7,8) 1.8979e-08  [8,9) 1.2772e-08  [9,10) 8.8607e-09
   times the primes counted by e681_census.c: model 57921 15265 6120 2997 1654 999 640 429 297 = 86322
   for [1e12,1e13); measured 79373 (measured/model 0.920; per block 0.80 to 0.97).
   predictions (primes from li): [1e13,2e13) 844 (blocks 216 158 119 91 71 56 44 36 29 24);
   [2e13,1e14) 141; [1e14,1e15) 0.42; [1e15,1e16) 1e-6.
   omega(2.5) = 0.56219 (exact (1+log 1.5)/2.5 = 0.56219), omega(30) = 0.56146 (e^-gamma = 0.56146).
*/
