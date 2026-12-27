# Where do the lower-tail events of reduced residues come from?
# n uniform modulo prod_{p<=L} p (independent uniform residues); S = number of k <= L with n+k
# free of primes <= L. Among the samples with S <= lambda/2, compare the count left after the
# small primes (<= 7, <= sqrt L) with its overall mean: if the ratio stays near 1, the deficit is
# made by the primes above sqrt L.
import numpy as np
rng = np.random.default_rng(21)

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

for L in [100, 200]:
    P = primes_upto(L); T = 400000 if L == 100 else 300000
    ks = np.arange(1, L + 1); surv = np.ones((T, L), bool); stages = {}
    cuts = [7, int(L ** 0.5), L]
    for p in P:
        r = rng.integers(0, p, T)
        surv &= ((r[:, None] + ks[None, :]) % p != 0)
        for c in cuts:
            if p == P[P <= c][-1]: stages[c] = surv.sum(1)
    S = stages[L]; lam = L * np.prod(1 - 1 / P); tail = S <= lam / 2
    print(f"L={L}: lambda={lam:.2f}, tail samples={tail.sum()}")
    for c in cuts:
        x = stages[c]
        print(f"   after primes <= {c}: mean {x.mean():.2f}; in tail samples {x[tail].mean():.2f}; ratio {x[tail].mean()/x.mean():.2f}")
# Output of 24 Dec 2026:
# L=100: tail samples=645; ratio after primes <= 7: 0.98, <= 10: 0.98, <= 100: 0.48
# L=200: tail samples=6;   ratio after primes <= 7: 0.99, <= 14: 0.96, <= 200: 0.47
