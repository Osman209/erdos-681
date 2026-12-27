# Greedy covering cost C_c(K) for the threshold p(n+k) > e^{ck}.
# Offsets k with ck < log 2 cannot be closed by any prime; for c < log 2 this is
# k = 1, and then no covering prime may sit on n+1 (n+1 must be able to be prime),
# so the class k = 1 mod p is forbidden for every p.
# Offset k may use prime p only if log p <= ck. Greedy: primes in increasing
# order, each takes the class covering most uncovered allowed offsets.
# A class mod Q = exp(C_c(K)) gives exceptions up to X = e^{2cK}/2 when
# C_c(K) < 2cK (for c < log 2 one also needs primes n+1 in the class).
import math, numpy as np
from sympy import primerange

def cost(K, c):
    ks = np.arange(1, K + 1); need = c * ks >= math.log(2); k1open = not need[0]
    unc = need.copy(); used = 0.0
    for p in primerange(2, 10**6):
        allowed = unc & (math.log(p) <= c * ks)
        if not allowed.any():
            if not unc.any(): break
            continue
        cnt = np.bincount(ks[allowed] % p, minlength=p).astype(float)
        if k1open: cnt[1 % p] = -1
        r = int(cnt.argmax())
        hit = allowed & (ks % p == r)
        if hit.any() and cnt[r] > 0: unc &= ~hit; used += math.log(p)
        if not unc.any(): break
    return used

for c in [0.6, 0.4, 0.36]:
    print("RESULT c=%.2f C/K (need < 2c=%.2f):" % (c, 2 * c),
          " ".join("%d:%.3f" % (K, cost(K, c) / K) for K in [100, 300, 1000, 3000]))
# last run:
# c=0.60: 100:0.490 300:0.456 1000:0.347 3000:0.282
# c=0.40: 100:0.490 300:0.456 1000:0.347 3000:0.282
# c=0.36: 100:0.490 300:0.472 1000:0.347 3000:0.294
