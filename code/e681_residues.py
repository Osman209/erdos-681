# Erdos 681: failure rate of primes q (n = q-1) split by q mod 3, 5, 7.
# A prime q "fails" if no odd k with k^4 < q+k has n+k composite and lpf(n+k) > k^2.
# Range: q in [1e6, 1e7). Runs in about 1 s with numpy.
import numpy as np, itertools, collections
N = 10**7 + 200
lpf = np.zeros(N, dtype=np.int32)
for p in range(2, int(N**0.5) + 1):
    if lpf[p] == 0:
        s = lpf[p*p::p]; s[s == 0] = p; lpf[p*p::p] = s
idx = np.nonzero(lpf == 0)[0]; lpf[idx] = idx
qs = np.nonzero((lpf == np.arange(N)) & (np.arange(N) >= 3))[0]
qs = qs[qs < 10**7]
ok = np.zeros(len(qs), bool)
for k in range(3, 60, 2):
    m = qs - 1 + k
    ok |= (k**4 < qs + k) & (lpf[m] > k*k) & (lpf[m] != m)
fail = ~ok
lo = qs >= 10**6
print("fail rate in [1e6,1e7):", round(fail[lo].mean(), 4))
r3, r5, r7 = qs % 3, qs % 5, qs % 7
rows = []
for a, b, c in itertools.product([1, 2], [1, 2, 3, 4], [1, 2, 3, 4, 5, 6]):
    s = lo & (r3 == a) & (r5 == b) & (r7 == c)
    openk = [k for k in range(3, 30, 2)
             if k % 3 != (1-a) % 3 and k % 5 != (1-b) % 5 and k % 7 != (1-c) % 7]
    rows.append((fail[s].mean(), a, b, c, openk[:4], s.sum()))
rows.sort()
for r in rows:
    print("rate=%.4f  q mod (3,5,7)=(%d,%d,%d)  first open k=%s  n=%d" % r)
d = collections.defaultdict(list)
for r in rows: d[r[4][0]].append((r[0], r[5]))
for k in sorted(d):
    w = np.array(d[k])
    print("first open k=%d: classes=%d  weighted fail=%.4f" % (k, len(w), (w[:,0]*w[:,1]).sum()/w[:,1].sum()))
