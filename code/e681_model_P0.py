# Erdos 681: no-fit failure model with the exact residues of q for all primes 3..P0.
# Primes p <= P0 with p <= k^2: close offset k exactly when p | n+k.
# Primes p <= P0 with p > k^2 that divide n+k: n+k is then surely composite.
# Primes P0 < p <= k^2: density (1 - 1/(p-1)) (or 1 if p | k-1), times Buchstab e^gamma*omega(u).
# Prime chance of n+k given q prime: Hardy-Littlewood S(k-1)/log q, conditioned on the
# known non-divisibility by 3..P0. Failure of q = product over open k of (1 - w_k).
# Range: q in [1e6, 1e7). Runs in about 10 s with numpy.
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
for i in range(i2 + 1, len(ug)):
    uw += om[i - i2]*du; om[i] = uw/ug[i]
EG = np.exp(0.5772156649); L = np.log(qs.astype(float))
cls = (qs % 3)*100 + (qs % 5)*10 + (qs % 7)

def model(P0):
    Ps = [p for p in PR[1:] if p <= P0]
    out = np.ones(len(qs))
    for k in K:
        h = k - 1; z = k*k; act = (k**4 < qs + k)
        closed = np.zeros(len(qs), bool); divbig = np.zeros(len(qs), bool)
        for p in Ps:
            r = (qs - 1 + k) % p == 0
            if p <= z: closed |= r
            else: divbig |= r
        rough = np.prod([1 if h % p == 0 else 1 - 1/(p-1) for p in PR if P0 < p <= z])
        fac = EG*np.interp(L/(2*np.log(k)), ug, om)
        S = 2*C2*np.prod([(p-1)/(p-2) for p in PR[1:] if h % p == 0])
        op = np.prod([1 if h % p == 0 else (p-2)/(p-1) for p in Ps])
        prime = np.where(divbig, 0.0, S/(L*op))
        w = np.clip(rough*fac - prime, 0, 1)
        o = act & ~closed; out[o] *= 1 - w[o]
    return out

for P0 in (7, 13, 23, 47):
    pp = model(P0)
    M, P, W = [], [], []
    for c in np.unique(cls):
        s = cls == c; M.append(fail[s].mean()); P.append(pp[s].mean()); W.append(s.sum())
    M, P, W = map(np.array, (M, P, W)); zz = (M - P)/np.sqrt(P*(1 - P)/W)
    parts = [(qs < 2e6), (qs >= 4e6) & (qs < 5e6), (qs >= 9e6)]
    print("P0=%2d  all meas=%.4f pred=%.4f  48 classes rms z=%.2f  " % (P0, fail.mean(), pp.mean(), np.sqrt((zz**2).mean()))
          + "  ".join("%.4f/%.4f" % (fail[s].mean(), pp[s].mean()) for s in parts))
