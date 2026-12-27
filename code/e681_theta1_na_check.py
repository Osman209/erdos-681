# Erdos 681, theta = 1, periodic (CRT) model: check of the conditional bound
#   P(N_L = 0 | residues mod primes <= L) <= prod_{k in A} (1 - u_k),
# where A = offsets k <= L with n+k free of primes p <= L, p < e^k, and
# u_k = prod_{L < p < e^k} (1 - 1/p).  Primes p <= L are drawn exactly; for p > L each
# prime hits at most one offset, and the hits of all primes in [e^{j-1}, e^j) are drawn as a
# Poisson number of (sample, offset) pairs, offset uniform among k >= j.
import numpy as np, math
rng = np.random.default_rng(5)

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

def run(L, T):
    P = primes_upto(int(math.exp(L)))
    lim = np.array([math.exp(k) for k in range(1, L + 1)])
    smallc = np.zeros((T, L), bool); freshc = np.zeros((T, L), bool)
    for p in P[P <= L]:
        r = rng.integers(0, p, T)
        for k in range(1, L + 1):
            if p < lim[k - 1]: smallc[:, k - 1] |= ((r + k) % p == 0)
    big = P[P > L]
    for j in range(1, L + 1):
        lo = lim[j - 2] if j >= 2 else 0
        sel = big[(big >= lo) & (big < lim[j - 1])]
        if len(sel) == 0: continue
        h = rng.poisson(T * (L - j + 1) * np.sum(1.0 / sel))
        freshc[rng.integers(0, T, h), rng.integers(j, L + 1, h) - 1] = True
    u = np.array([np.prod(1 - 1 / big[big < lim[k - 1]]) if (big < lim[k - 1]).any() else 1.0
                  for k in range(1, L + 1)])
    A = ~smallc
    openk = A & ~freshc
    return np.mean(~openk.any(1)), np.prod(np.where(A, 1 - u, 1.0), axis=1).mean()

if __name__ == "__main__":
    for L in [10, 15]:
        p0, b = run(L, 100000)
        print(f"L={L}: P(N=0)={p0:.4f}  E[prod_(k in A)(1-u_k)]={b:.4f}")
# Output of 24 Dec 2026:
# L=10: P(N=0)=0.0975  E[prod]=0.0985
# L=15: P(N=0)=0.0806  E[prod]=0.0815
