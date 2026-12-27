# Erdos 681, exponential condition p(n+k) > exp(k^theta).
# For windows of 10^6 consecutive n starting at N, prints the share of n for which
# no k has n+k composite and p(n+k) > exp(k^theta) (all n, not only n = q-1).
# Only k with exp(2 k^theta) <= N can help, since such n+k is at least exp(2 k^theta).
import numpy as np, math

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

PR = primes_upto(2_000_000)

def lpf_window(A, L):
    """least prime factor of A..A+L-1; 0 where the number is prime"""
    lp = np.zeros(L, np.int64); lim = int(math.isqrt(A + L)) + 1
    for p in PR[PR <= lim]:
        st = (-A) % p
        seg = lp[st::p]; m = seg == 0; seg[m] = p; lp[st::p] = seg
    idx = np.arange(A, A + L); lp[lp == idx] = 0
    return lp

def exc_rate(N, L, theta):
    kmax = 1
    while math.exp(2 * (kmax + 1) ** theta) <= N: kmax += 1
    lp = lpf_window(N + 1, L + kmax)
    good = np.zeros(L, bool)
    for k in range(1, kmax + 1):
        seg = lp[k - 1:k - 1 + L]
        good |= (seg > 0) & (seg > math.exp(k ** theta))
    return 1 - good.mean(), kmax

if __name__ == "__main__":
    for theta in [0.8, 1.0, 1.5]:
        out = []
        for N in [10**6, 10**8, 10**10, 10**12]:
            r, km = exc_rate(N, 10**6, theta)
            out.append(f"N=1e{int(math.log10(N))}: {r:.4f} (kmax {km})")
        print(f"theta={theta}: " + "; ".join(out))
# Output of 24 Dec 2026:
# theta=0.8: 0.2194, 0.1527, 0.1097, 0.0829
# theta=1.0: 0.3333, 0.2706, 0.2270, 0.1964
# theta=1.5: 0.4457, 0.4012, 0.3696, 0.3500
