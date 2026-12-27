# Erdos 681: out-of-range test of the no-fit model (exact residues up to P0 = 47,
# Buchstab rough density, Hardy-Littlewood prime chance) on q in [1e9, 1e10).
# Twelve random windows of length 1e6 are sieved exactly (segmented least prime factor),
# every prime q there is checked directly, and the model is evaluated on the same q.
# Runs in about 1 minute with numpy.
import numpy as np

def small_primes(n):
    s = np.ones(n+1, bool); s[:2] = False
    for p in range(2, int(n**.5) + 1):
        if s[p]: s[p*p::p] = False
    return np.nonzero(s)[0]

PR = small_primes(4*10**6)
C2 = np.prod(1 - 1/(PR[1:].astype(float) - 1)**2)
du = 1e-3; ug = np.arange(1, 30 + du/2, du); om = np.zeros_like(ug)
i2 = int(round(1/du)); om[:i2+1] = 1/ug[:i2+1]; uw = ug[i2]*om[i2]
for i in range(i2 + 1, len(ug)):          # Buchstab: (u omega)' = omega(u-1)
    uw += om[i - i2]*du; om[i] = uw/ug[i]
EG = np.exp(0.5772156649)
logc = np.concatenate([[0], np.cumsum(np.log(1 - 1/(PR.astype(float) - 1 + (PR == 2))))])

def seg_lpf(A, L):
    lp = np.zeros(L, np.int64)
    for p in PR:
        p = int(p)
        if p*p >= A + L: break
        st = max(p*p, ((A + p - 1)//p)*p)
        sl = lp[st-A::p]; sl[sl == 0] = p; lp[st-A::p] = sl
    return lp   # 0 means no factor below sqrt(A+L), i.e. prime

def model_fail(q, P0=47):
    q = q.astype(np.int64); L = np.log(q.astype(float)); out = np.ones(len(q))
    Ps = [int(p) for p in PR[1:] if p <= P0]
    iP0 = np.searchsorted(PR, P0, side='right')
    for k in range(3, int(q.max()**0.25) + 3, 2):
        act = (k**4 < q + k)
        if not act.any(): break
        h = k - 1; z = k*k
        closed = np.zeros(len(q), bool); divbig = np.zeros(len(q), bool)
        for p in Ps:
            r = ((q - 1 + k) % p == 0)
            if p <= z: closed |= r
            else: divbig |= r
        iz = np.searchsorted(PR, z, side='right')
        lr = logc[iz] - logc[iP0] if iz > iP0 else 0.0
        hp = [int(p) for p in PR[1:] if p <= max(h, 3) and h % p == 0]
        for p in hp:
            if P0 < p <= z: lr -= np.log(1 - 1/(p - 1))
        fac = EG*np.interp(L/(2*np.log(k)), ug, om)
        S = 2*C2*np.prod([(p-1)/(p-2) for p in hp])
        op = np.prod([1 if h % p == 0 else (p-2)/(p-1) for p in Ps])
        prime = np.where(divbig, 0.0, S/(L*op))
        w = np.clip(np.exp(lr)*fac - prime, 0, 1)
        o = act & ~closed; out[o] *= 1 - w[o]
    return out

rng = np.random.default_rng(7); Lw = 10**6; meas = []; pred = []
for t in range(12):
    A = int(rng.integers(10**9, 10**10 - Lw - 400))
    lp = seg_lpf(A, Lw + 400)
    pos = np.nonzero(lp[:Lw] == 0)[0]; pos = pos[(A + pos) % 2 == 1]
    q = A + pos; ok = np.zeros(len(q), bool)
    for k in range(3, 320, 2):
        l = lp[pos - 1 + k]
        ok |= (k**4 < q + k) & (l != 0) & (l > k*k)
    meas.append(~ok); pred.append(model_fail(q))
meas = np.concatenate(meas); pred = np.concatenate(pred)
print("primes=%d measured fail=%.5f (%d) predicted=%.5f se=%.5f"
      % (len(meas), meas.mean(), meas.sum(), pred.mean(), np.sqrt(pred.mean()*(1 - pred.mean())/len(meas))))
