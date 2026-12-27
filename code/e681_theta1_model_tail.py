# Erdos 681, exponential condition p(n+k) > exp(k^theta), theta = 1, periodic (CRT) model.
# n's residues modulo the primes below exp(K) are independent and uniform; offset k <= K is
# "open" when no prime p < exp(k) divides n+k. N = number of open offsets.
# Prints P(N = 0), E N, Var N / (E N)^2 for K = 6..18.
# Primes p <= 2K are drawn exactly; for p > 2K at most one offset can be hit, and the hits of
# all primes in one range [exp(j-1), exp(j)) are drawn as a Poisson number of (sample, offset)
# pairs with the offset uniform among k >= j (a Poisson approximation to independent 1/p hits).
import numpy as np, math
rng = np.random.default_rng(7)

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

PRIMES = primes_upto(int(math.exp(18)) + 10)

def model(theta, K, T=200000):
    lim = np.array([math.exp(k ** theta) for k in range(1, K + 1)])
    P = PRIMES[PRIMES < lim.max()]
    closed = np.zeros((T, K), bool)
    for p in P[P <= 2 * K]:
        r = rng.integers(0, p, T)
        for k in range(1, K + 1):
            if p < lim[k - 1]: closed[:, k - 1] |= ((r + k) % p == 0)
    big = P[P > 2 * K]
    for j in range(1, K + 1):
        lo = lim[j - 2] if j >= 2 else 0
        sel = big[(big >= lo) & (big < lim[j - 1])]
        if len(sel) == 0: continue
        h = rng.poisson(T * (K - j + 1) * np.sum(1.0 / sel))
        closed[rng.integers(0, T, h), rng.integers(j, K + 1, h) - 1] = True
    N = (~closed).sum(1)
    return np.mean(N == 0), N.mean(), N.var()

if __name__ == "__main__":
    for K in [6, 9, 12, 15, 18]:
        p0, mu, v = model(1.0, K)
        print(f"K={K}: P(N=0)={p0:.4f} EN={mu:.3f} Var/EN^2={v/mu**2:.3f} 1/EN={1/mu:.3f}")
# Output of 24 Dec 2026:
# K=6:  P(N=0)=0.1312 EN=1.243 Var/EN^2=0.323
# K=9:  P(N=0)=0.1134 EN=1.457 Var/EN^2=0.331
# K=12: P(N=0)=0.0849 EN=1.608 Var/EN^2=0.289
# K=15: P(N=0)=0.0807 EN=1.728 Var/EN^2=0.297
# K=18: P(N=0)=0.0681 EN=1.827 Var/EN^2=0.279
