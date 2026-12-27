# Erdos 681 with exponent c: for each prime q < 1e7 (n = q-1), the least k with n+k
# composite and lpf(n+k) > k^c. Reports, for c = 0.25, 0.5, 1, 2, how many q have no
# such k below 4000 and the largest least k per decade. About 10 s with numpy.
import numpy as np
N = 10**7 + 5000
lpf = np.zeros(N, dtype=np.int32)
for p in range(2, int(N**0.5) + 1):
    if lpf[p] == 0:
        s = lpf[p*p::p]; s[s == 0] = p; lpf[p*p::p] = s
idx = np.nonzero(lpf == 0)[0]; lpf[idx] = idx
qs = np.nonzero((lpf == np.arange(N)) & (np.arange(N) >= 3))[0]; qs = qs[qs < 10**7]
for c in (0.25, 0.5, 1.0, 2.0):
    best = np.zeros(len(qs), np.int32); alive = np.ones(len(qs), bool)
    for k in range(2, 4000):
        ia = np.nonzero(alive)[0]
        if len(ia) == 0: break
        m = qs[ia] - 1 + k; l = lpf[m]
        ok = (l != m) & (l > k**c)
        best[ia[ok]] = k; alive[ia[ok]] = False
    out = [int(best[(qs >= lo) & (qs < hi) & ~alive].max())
           for lo, hi in ((10**4, 10**5), (10**5, 10**6), (10**6, 10**7))]
    print("c=%.2f: no k below 4000 for %d primes; largest least k per decade: %s" % (c, alive.sum(), out))
