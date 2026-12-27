# Erdos 681, exponential condition p(n+k) > exp(k^theta), periodic model.
# c(theta, K) = share of residue classes of n (modulo all primes up to exp(K^theta))
# for which no offset k <= K is "open" (no prime p <= exp(k^theta) divides n+k).
# Exact, by inclusion-exclusion over the set T of offsets required to be open:
#   c = sum_T (-1)^|T| prod_p (1 - nu_p(T)/p),
# nu_p(T) = number of distinct classes -k mod p, k in T with p <= exp(k^theta).
import numpy as np, math, itertools

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

def cK(theta, K):
    lim = [math.exp(k ** theta) for k in range(1, K + 1)]
    P = primes_upto(int(max(lim)))
    tot = 0.0
    for m in range(K + 1):
        for T in itertools.combinations(range(1, K + 1), m):
            top = max([lim[k - 1] for k in T], default=0)
            logpr = 0.0
            for p in P:
                if p > top: break
                act = [k for k in T if p <= lim[k - 1]]
                nu = len(set((-k) % p for k in act))
                if nu >= p: logpr = -np.inf; break
                logpr += math.log1p(-nu / p)
            tot += (-1) ** m * math.exp(logpr)
    return tot

if __name__ == "__main__":
    for K in [3, 4, 5]:
        print(f"theta=1.5 K={K}: c={cK(1.5, K):.4f}")
# Output of 24 Dec 2026: K=3: 0.3082, K=4: 0.2562, K=5: 0.2562
# (a Monte Carlo run with independent residues gave 0.3082, 0.2562, 0.2553).
# K=5 equals K=4 because every odd k is open only if n is even, and then k=1
# (limit e < 3, so only the prime 2 counts) is open too.
