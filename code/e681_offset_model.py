# Erdos 681: test of the "independent open offsets" model.
# Predicted failure of a residue class = product over offsets k left open by the
# small primes of (1 - w_k), where w_k = success rate of offset k when open,
# estimated on a random half of the primes and tested on the other half.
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

def closed(ps):
    C = np.zeros((len(qs), len(K)), bool)
    for j, k in enumerate(K):
        for p in ps:
            if p <= k*k: C[:, j] |= ((qs - 1 + k) % p == 0)
    return C

half = np.random.default_rng(1).random(len(qs)) < 0.5
for ps in ([3, 5, 7], [3, 5, 7, 11, 13]):
    C = closed(ps)
    w = np.array([G[half & ~C[:, j], j].mean() for j in range(len(K))])
    print(ps, "w_k for k=3..21:", np.round(w[:10], 3))
    code = np.zeros(len(qs), np.int64)
    for p in ps: code = code*100 + qs % p
    M, P, W = [], [], []
    for c in np.unique(code):
        s = (code == c) & ~half
        if s.sum() < 50: continue
        i0 = np.nonzero(code == c)[0][0]
        M.append(fail[s].mean()); P.append(np.prod(1 - w[~C[i0]])); W.append(s.sum())
    M, P, W = map(np.array, (M, P, W))
    z = (M - P) / np.sqrt(P*(1 - P)/W)
    print("  classes=%d corr=%.4f measured %.3f..%.3f  ratio=%.3f  rms z=%.2f"
          % (len(M), np.corrcoef(M, P)[0, 1], M.min(), M.max(),
             (M*W).sum()/(P*W).sum(), np.sqrt((z**2).mean())))
