# Erdos 681: expected number of exceptional primes q (n = q-1 with no valid k) per decade,
# from the no-fit model (exact residues up to 47, Buchstab rough density, Hardy-Littlewood).
# 20000 random primes per decade (Miller-Rabin, deterministic below 3.3e24); the prime count
# of the decade is li(10^(d+1)) - li(10^d). Note: the prime table stops at 1.1e7, so for
# q above 1.2e14 the roughness of the largest offsets is slightly overestimated
# (failure slightly underestimated). Runs in about 1 minute.
import numpy as np, math
from scipy.special import expi

def small_primes(n):
    s = np.ones(n+1, bool); s[:2] = False
    for p in range(2, int(n**.5) + 1):
        if s[p]: s[p*p::p] = False
    return np.nonzero(s)[0]

PR = small_primes(11*10**6)
C2 = np.prod(1 - 1/(PR[1:].astype(float) - 1)**2)
du = 1e-3; ug = np.arange(1, 30 + du/2, du); om = np.zeros_like(ug)
i2 = int(round(1/du)); om[:i2+1] = 1/ug[:i2+1]; uw = ug[i2]*om[i2]
for i in range(i2 + 1, len(ug)):
    uw += om[i - i2]*du; om[i] = uw/ug[i]
EG = np.exp(0.5772156649)
logc = np.concatenate([[0], np.cumsum(np.log(1 - 1/(PR.astype(float) - 1 + (PR == 2))))])

def is_prime(n):
    if n < 2: return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0: return n == p
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        x = pow(a, d, n)
        if x in (1, n - 1): continue
        for _ in range(s - 1):
            x = x*x % n
            if x == n - 1: break
        else: return False
    return True

def model_fail(q, P0=47):
    q = q.astype(np.int64); L = np.log(q.astype(float)); out = np.ones(len(q))
    Ps = [int(p) for p in PR[1:] if p <= P0]; iP0 = np.searchsorted(PR, P0, side='right')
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
        hp = [p for p in range(3, h + 1, 2) if h % p == 0 and is_prime(p)]
        for p in hp:
            if P0 < p <= z: lr -= math.log(1 - 1/(p - 1))
        fac = EG*np.interp(L/(2*math.log(k)), ug, om)
        S = 2*C2*np.prod([(p-1)/(p-2) for p in hp])
        op = np.prod([1 if h % p == 0 else (p-2)/(p-1) for p in Ps])
        prime = np.where(divbig, 0.0, S/(L*op))
        w = np.clip(np.exp(lr)*fac - prime, 0, 1)
        o = act & ~closed; out[o] *= 1 - w[o]
    return out

li = lambda x: expi(math.log(x))
rng = np.random.default_rng(11); ns = 20000
for d in range(9, 15):
    lo, hi = 10**d, 10**(d + 1); qs = []
    while len(qs) < ns:
        x = int(rng.integers(lo//2, hi//2))*2 + 1
        if is_prime(x): qs.append(x)
    f = model_fail(np.array(qs, np.int64))
    npr = li(hi) - li(lo)
    print("[1e%d,1e%d): primes=%.3e  mean fail=%.3e (+-%.1e)  expected exceptions=%.3e"
          % (d, d + 1, npr, f.mean(), f.std()/math.sqrt(ns), npr*f.mean()))
