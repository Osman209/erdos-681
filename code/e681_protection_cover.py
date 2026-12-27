# "Collective protection obligations" for Problem 681 (threshold k^2):
# an exception n needs every offset 2 <= k <= K closed by a prime p <= k^2
# (p | n+k), with n+1 left prime. Greedy residue choice, primes in increasing
# order, class k = 1 forbidden. Prints log Q (Q = product of primes used)
# against log X = 4 log K, the size at which K = X^{1/4} is the full witness range.
import math, numpy as np
from sympy import primerange

def cover(K):
    ks = np.arange(2, K + 1); unc = np.ones(len(ks), bool); logQ = 0.0; used = 0
    for p in primerange(2, K * K + 1):
        allowed = unc & (ks * ks >= p)
        if not allowed.any():
            if not unc.any(): break
            continue
        cnt = np.bincount(ks[allowed] % p, minlength=p).astype(float); cnt[1 % p] = -1
        r = int(cnt.argmax())
        if cnt[r] <= 0: continue
        unc &= ~(allowed & (ks % p == r)); logQ += math.log(p); used += 1
        if not unc.any(): break
    return logQ, used, int(unc.sum())

for K in [50, 100, 200, 400, 800]:
    lq, u, left = cover(K)
    print("RESULT K=%d primes=%d left_open=%d logQ=%.1f  4logK=%.1f  ratio=%.1f" % (K, u, left, lq, 4 * math.log(K), lq / (4 * math.log(K))))
# last run (25 Dec 2026, output verbatim):
# RESULT K=50 primes=12 left_open=0 logQ=29.6  4logK=15.6  ratio=1.9
# RESULT K=100 primes=17 left_open=0 logQ=49.0  4logK=18.4  ratio=2.7
# RESULT K=200 primes=27 left_open=0 logQ=93.0  4logK=21.2  ratio=4.4
# RESULT K=400 primes=39 left_open=0 logQ=151.9  4logK=24.0  ratio=6.3
# RESULT K=800 primes=64 left_open=0 logQ=288.5  4logK=26.7  ratio=10.8
