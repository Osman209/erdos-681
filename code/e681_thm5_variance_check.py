# Erdos 681, Theorem 5 (theta = 1): check of the periodic-model inequalities in a small case.
# w = 2, W = 2, J = 4, offsets k_i = r + i*W, residues of n modulo primes w < p < e^{k_J}
# drawn independently and uniformly (Chinese remainder theorem model).
# Checks: (1) Var N from the exact pair formula equals the Monte Carlo variance;
# (2) Pr(k_i, k_j open) <= a_i a_j prod_{p | j-i, p > w} p/(p-1);
# (3) Var N <= E N + 2 (E N)^2 * (2/w).
import numpy as np, math
rng = np.random.default_rng(1)

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

w, W, J = 2, 2, 4
for r in [1, 2]:
    ks = [r + i * W for i in range(1, J + 1)]
    P = primes_upto(int(math.exp(max(ks)))); P = P[P > w]
    T = 200000
    opens = np.ones((T, J), bool)
    for p in P:
        res = rng.integers(0, p, T)
        for i, k in enumerate(ks):
            if p < math.exp(k): opens[:, i] &= ((res + k) % p != 0)
    a = np.array([np.prod([1 - 1 / p for p in P if p < math.exp(k)]) for k in ks])
    N = opens.sum(1)
    var_exact = sum(a * (1 - a)); worst = 0
    for i in range(J):
        for j in range(i + 1, J):
            pr = 1.0
            for p in P:
                ci = p < math.exp(ks[i]); cj = p < math.exp(ks[j])
                if ci and cj: pr *= (1 - 1 / p) if (ks[j] - ks[i]) % p == 0 else (1 - 2 / p)
                elif cj: pr *= 1 - 1 / p
            bound = a[i] * a[j] * np.prod([p / (p - 1) for p in P if (j - i) % p == 0])
            worst = max(worst, pr / bound)
            var_exact += 2 * (pr - a[i] * a[j])
    EN = a.sum()
    print(f"r={r}: MC P(N=0)={np.mean(N==0):.4f}, EN={EN:.3f}, VarMC={N.var():.4f}, "
          f"VarExact={var_exact:.4f}, bound={EN + 2 * EN**2 * (2 / w):.3f}, max pair/bound={worst:.3f}")
# Output of 24 Dec 2026:
# r=1: MC P(N=0)=0.3393, EN=0.849, VarMC=0.5265, VarExact=0.5265, bound=2.291, max pair/bound=0.890
# r=2: MC P(N=0)=0.4220, EN=0.710, VarMC=0.4876, VarExact=0.4869, bound=1.718, max pair/bound=0.883
