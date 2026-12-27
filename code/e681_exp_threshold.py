# Erdos 681 with k^2 replaced by exp(k^theta): for each prime q < 1e7 (n = q-1), is there
# k with n+k composite and lpf(n+k) > exp(k^theta)? (k is searched while exp(k^theta)^2
# stays below the sieve range.) Prints the failure rate per decade for theta = 0.3, 0.45, 0.6.
import numpy as np, math
N = 10**7 + 20000
lpf = np.zeros(N, dtype=np.int32)
for p in range(2, int(N**0.5) + 1):
    if lpf[p] == 0:
        s = lpf[p*p::p]; s[s == 0] = p; lpf[p*p::p] = s
idx = np.nonzero(lpf == 0)[0]; lpf[idx] = idx
qs = np.nonzero((lpf == np.arange(N)) & (np.arange(N) >= 3))[0]; qs = qs[qs < 10**7]
for th in (0.3, 0.45, 0.6):
    alive = np.ones(len(qs), bool)
    for k in range(2, 15000):
        thr = math.exp(k**th)
        if thr**2 > N: break
        ia = np.nonzero(alive)[0]
        m = qs[ia] - 1 + k; l = lpf[m]
        alive[ia[(l != m) & (l > thr)]] = False
    rates = ["%.4f" % alive[(qs >= lo) & (qs < hi)].mean()
             for lo, hi in ((10**4, 10**5), (10**5, 10**6), (10**6, 10**7))]
    print("theta=%.2f  fail rate per decade [1e4,1e5) [1e5,1e6) [1e6,1e7): %s" % (th, rates))
