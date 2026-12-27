# Exceptions of Problem 681 (d = 2) up to 2e7, and whether an exception n forces extra exceptions just below it:
# mean number of exceptions in [n-H, n) given n exceptional, against H times the average density.
import numpy as np
N = 20_000_000 + 200
spf = np.zeros(N + 1, dtype=np.int32)
for p in range(2, int(N**.5) + 1):
    if spf[p] == 0:
        idx = np.arange(p * p, N + 1, p); m = spf[idx] == 0; spf[idx[m]] = p
isprime = (spf == 0); isprime[:2] = False
spf[isprime] = np.nonzero(isprime)[0].astype(np.int32)
d = 2
n = np.nonzero(isprime[2:N - 200])[0] + 2 - 1      # only n = q - 1, q prime, can fail
n = n[n >= 10]
saved = np.zeros(n.size, bool)
for k in range(1, 80):                              # k <= (n+k)^{1/4} < 80 here
    m = n + k
    saved |= (~isprime[m]) & (spf[m].astype(np.int64) > k**d)
exc = n[~saved]
print("RESULT exceptions <= 2e7:", exc.size, "largest", exc[-5:])
big = exc[exc >= 10**6]; dens = big.size / (2e7 - 1e6)
for H in (100, 1000, 10**4):
    cnt = np.searchsorted(exc, big) - np.searchsorted(exc, big - H)
    print("RESULT H=%d: given n exceptional %.3f ; H*density %.3f" % (H, cnt.mean(), H * dens))
