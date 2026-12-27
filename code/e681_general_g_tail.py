# Erdos 681 family, threshold p(n+k) > exp(g(k)) with g(k) = c*k, periodic (CRT) model.
# P(N=0) for several numbers K of offsets, and the slope of log P against log K, compared with
# the prediction -e^{-gamma}/c of the general rate exp(-e^{-gamma} * sum log L / g(k)).
# Same Poisson scheme for primes > 2K as e681_theta1_model_tail.py.
import numpy as np, math
rng = np.random.default_rng(3)

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

PRIMES = primes_upto(int(math.exp(18)) + 10)

def model(c, K, T=200000):
    lim = np.array([math.exp(c * k) for k in range(1, K + 1)])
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
    return np.mean(closed.all(1))

if __name__ == "__main__":
    for c, Ks in [(1.0, [6, 9, 12, 18]), (2.0, [3, 5, 7, 9])]:
        ps = [model(c, K) for K in Ks]
        sl = np.polyfit(np.log(Ks), np.log(ps), 1)[0]
        print(f"g(k)={c}k: K={Ks} P(N=0)={[round(x,4) for x in ps]} slope={sl:.2f} predicted={-0.5615/c:.2f}")
# Output of 24 Dec 2026:
# g(k)=1.0k: P(N=0)=[0.1304, 0.1135, 0.0855, 0.0672] slope=-0.63 predicted=-0.56
# g(k)=2.0k: P(N=0)=[0.5641, 0.4787, 0.4348, 0.403]  slope=-0.31 predicted=-0.28
# (c=0.5 is trivial: exp(0.5) < 2, so k=1 is always open.)
