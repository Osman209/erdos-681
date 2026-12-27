# CRT construction of exceptions for the threshold p(n+k) > e^k (theta = 1).
# Greedy: for each prime p in increasing order choose the class of k mod p
# covering the most uncovered offsets k <= K with p <= e^k (2 is forced to
# cover the odd k, since k = 1 can only be closed by 2). Every n in the
# resulting class mod Q, n <= X, is exceptional, because k > K = (1/2)log(2X)
# can never help (a composite n+k with p(n+k) > e^k needs n+k > e^{2k}).
# Prints log Q / log X: E_1(X) >= X/Q - 1.
import math, numpy as np
from sympy import primerange
from sympy.ntheory.modular import crt

def build(K):
    ks = np.arange(1, K + 1); unc = np.ones(K, bool); res = {}
    for p in primerange(2, 10**7):
        allowed = unc & (np.log(p) <= ks)
        if p == 2:
            c = 1
        else:
            if not allowed.any():
                if not unc.any(): break
                continue
            cnt = np.bincount(ks[allowed] % p, minlength=p); c = int(cnt.argmax())
        hit = allowed & (ks % p == c)
        if hit.any(): res[p] = c; unc &= ~hit
        if not unc.any(): break
    return res

for e10 in [30, 100, 300, 1000, 3000, 10000, 30000]:
    logX = e10 * math.log(10); K = math.floor(0.5 * (logX + math.log(2)))
    r = build(K); logQ = sum(math.log(p) for p in r)
    print("RESULT X=1e%d K=%d primes=%d max_p=%d logQ/logX=%.4f" % (e10, K, len(r), max(r), logQ / logX))

logX = 30 * math.log(10); K = math.floor(0.5 * (logX + math.log(2))); r = build(K); ps = list(r)
n0, Q = crt(ps, [(-r[p]) % p for p in ps]); n = int(n0) + int(Q)
ok = all(any((n + k) % p == 0 and p <= math.exp(k) and n + k > p for p in ps) for k in range(1, K + 1))
print("RESULT n=%d Q=%d all k<=K closed: %s" % (n, int(Q), ok))
