# Erdos 681: failure rate predicted with NO fitted parameter, vs measured.
# For each prime q (n = q-1) and each odd offset k left open by 3, 5, 7:
#   w_k = (density of m = n+k with no prime factor in [11, k^2], given q prime)
#         - (chance m is prime, given q prime)            [Hardy-Littlewood, h = k-1]
# Rough density: product of (1 - 1/(p-1)) over p not dividing k-1, times the
# Buchstab factor e^gamma * omega(u), u = log q / (2 log k). "mertens" = without it.
# Failure of q = product over open k (with k^4 < q+k) of (1 - w_k).
# Range: q in [1e6, 1e7). Runs in a few seconds with numpy.
import numpy as np
N = 10**7 + 200
lpf = np.zeros(N, dtype=np.int32)
for p in range(2, int(N**0.5) + 1):
    if lpf[p] == 0:
        s = lpf[p*p::p]; s[s == 0] = p; lpf[p*p::p] = s
idx = np.nonzero(lpf == 0)[0]; lpf[idx] = idx
qs = np.nonzero((lpf == np.arange(N)) & (np.arange(N) >= 3))[0]
qs = qs[(qs >= 10**6) & (qs < 10**7)]
K = list(range(3, 60, 2))
G = np.zeros((len(qs), len(K)), bool)
for j, k in enumerate(K):
    m = qs - 1 + k
    G[:, j] = (k**4 < qs + k) & (lpf[m] > k*k) & (lpf[m] != m)
fail = ~G.any(1)
PR = [p for p in range(2, 4000) if lpf[p] == p]
C2 = np.prod([1 - 1/(p-1)**2 for p in PR[1:]])
du = 1e-3; ug = np.arange(1, 12 + du/2, du); om = np.zeros_like(ug)
i2 = int(round(1/du)); om[:i2+1] = 1/ug[:i2+1]; uw = ug[i2]*om[i2]
for i in range(i2 + 1, len(ug)):          # (u omega)' = omega(u-1)
    uw += om[i - i2]*du; om[i] = uw/ug[i]
EG = np.exp(0.5772156649)
L = np.log(qs.astype(float))
pM = np.ones(len(qs)); pB = np.ones(len(qs))
for j, k in enumerate(K):
    h = k - 1
    openm = (k**4 < qs + k)
    for p in (3, 5, 7): openm &= ((qs - 1 + k) % p != 0)
    rough = np.prod([1 if h % p == 0 else 1 - 1/(p-1) for p in PR if 11 <= p <= k*k])
    fac = EG*np.interp(L/(2*np.log(k)), ug, om)
    S = 2*C2*np.prod([(p-1)/(p-2) for p in PR[1:] if h % p == 0])
    op = np.prod([1 if h % p == 0 else (p-2)/(p-1) for p in (3, 5, 7)])
    pr = S/(L*op)
    if k <= 31:
        print("k=%2d measured w=%.4f  mertens=%.4f  buchstab=%.4f"
              % (k, G[openm, j].mean(), np.clip(rough - pr, 0, 1)[openm].mean(),
                 np.clip(rough*fac - pr, 0, 1)[openm].mean()))
    pM[openm] *= 1 - np.clip(rough - pr, 0, 1)[openm]
    pB[openm] *= 1 - np.clip(rough*fac - pr, 0, 1)[openm]
print("all: measured=%.4f mertens=%.4f buchstab=%.4f" % (fail.mean(), pM.mean(), pB.mean()))
cls = (qs % 3)*100 + (qs % 5)*10 + (qs % 7)
for nm, pp in (("mertens", pM), ("buchstab", pB)):
    M, P, W = [], [], []
    for c in np.unique(cls):
        s = cls == c; M.append(fail[s].mean()); P.append(pp[s].mean()); W.append(s.sum())
    M, P, W = map(np.array, (M, P, W)); z = (M - P)/np.sqrt(P*(1 - P)/W)
    print("%s 48 classes: corr=%.4f max|diff|=%.4f rms z=%.2f"
          % (nm, np.corrcoef(M, P)[0, 1], np.abs(M - P).max(), np.sqrt((z**2).mean())))
for lo, hi in [(1e6, 2e6), (4e6, 5e6), (9e6, 1e7)]:
    s = (qs >= lo) & (qs < hi)
    print("[%.0e,%.0e): measured=%.4f buchstab=%.4f" % (lo, hi, fail[s].mean(), pB[s].mean()))
