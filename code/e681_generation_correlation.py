# Does closing the first generation of offsets (k <= 8) make the next generation (9 <= k < 64) harder to close?
# n = q - 1, q prime in [1e6, 2e7], d = 2. Prints P(gen1 closed), P(gen2 closed), P(gen2 | gen1) and the ratio.
import numpy as np
N = 20_000_000 + 200
spf = np.zeros(N + 1, dtype=np.int32)
for p in range(2, int(N**.5) + 1):
    if spf[p] == 0:
        idx = np.arange(p * p, N + 1, p); m = spf[idx] == 0; spf[idx[m]] = p
isprime = (spf == 0); isprime[:2] = False
spf[isprime] = np.nonzero(isprime)[0].astype(np.int32)
n = np.nonzero(isprime[2:N - 200])[0] + 2 - 1
n = n[n >= 10**6]
def good(k):
    m = n + k; return (~isprime[m]) & (spf[m].astype(np.int64) > k * k)
g1 = np.zeros(n.size, bool); g2 = np.zeros(n.size, bool)
for k in range(1, 9): g1 |= good(k)
for k in range(9, 64): g2 |= good(k)
A, B = ~g1, ~g2
print("RESULT P(gen1)=%.4f P(gen2)=%.4f P(gen2|gen1)=%.4f ratio=%.3f" % (A.mean(), B.mean(), (A & B).mean() / A.mean(), (A & B).mean() / A.mean() / B.mean()))
