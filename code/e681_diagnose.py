# Erdos 681: model vs direct measurement at two heights (windows in [1.0e11,1.2e11) and
# [5.0e11,5.2e11)), and the per-offset split of w_k into its roughness part and its
# primality part, measured vs model. Needs e681_decades.py in the same folder.
# Runs in about 20 s.
import numpy as np, math
exec(open('e681_decades.py').read().split('li = lambda')[0])

P1e6 = PR[PR < 10**6 + 10]
def seg_lpf(A, L):
    lp = np.zeros(L, np.int32)
    for p in P1e6:
        p = int(p)
        if p*p >= A + L: break
        st = max(p*p, ((A + p - 1)//p)*p)
        sl = lp[st-A::p]; sl[sl == 0] = p; lp[st-A::p] = sl
    return lp

Ps = [int(p) for p in PR[1:] if p <= 47]; iP0 = np.searchsorted(PR, 47, side='right')
def comp(q, k):   # closed by primes <= 47, model roughness, model prime chance
    L = np.log(q.astype(float)); h = k - 1; z = k*k
    closed = np.zeros(len(q), bool); divbig = np.zeros(len(q), bool)
    for p in Ps:
        r = ((q - 1 + k) % p == 0)
        if p <= z: closed |= r
        else: divbig |= r
    iz = np.searchsorted(PR, z, side='right'); lr = logc[iz] - logc[iP0] if iz > iP0 else 0.0
    hp = [p for p in range(3, h + 1, 2) if h % p == 0 and is_prime(p)]
    for p in hp:
        if 47 < p <= z: lr -= math.log(1 - 1/(p - 1))
    rough = np.exp(lr)*EG*np.interp(L/(2*math.log(k)), ug, om)
    S = 2*C2*np.prod([(p-1)/(p-2) for p in hp])
    op = np.prod([1 if h % p == 0 else (p-2)/(p-1) for p in Ps])
    return closed, rough, np.where(divbig, 0.0, S/(L*op))

KS = [3, 5, 9, 15, 25, 45, 75, 125, 201, 301, 401, 501]
for lab, lo, hi, nw in (("1e11", 1.0e11, 1.2e11, 15), ("5e11", 5.0e11, 5.2e11, 40)):
    rng = np.random.default_rng(int(lo) % 997); nq = nf = 0; samp = []
    acc = {k: [0, 0.0, 0.0, 0.0, 0.0] for k in KS}
    for t in range(nw):
        A = int(rng.integers(int(lo), int(hi)))
        lp = seg_lpf(A, 10**7 + 2100)
        pos = np.nonzero(lp[:10**7] == 0)[0]; pos = pos[(A + pos) % 2 == 1]; q = A + pos
        alive = np.ones(len(q), bool)
        for k in range(3, 1002, 2):
            ia = np.nonzero(alive)[0]
            if len(ia) == 0: break
            l = lp[pos[ia] - 1 + k]
            alive[ia[(k**4 < q[ia] + k) & (l != 0) & (l > k*k)]] = False
        nq += len(q); nf += alive.sum(); samp += list(rng.choice(q, 1500, replace=False))
        sub = rng.choice(len(q), 60000, replace=False)
        for k in KS:
            cl, ro, pr = comp(q[sub], k); o = ~cl; l = lp[pos[sub] - 1 + k]; a = acc[k]
            a[0] += o.sum(); a[1] += ((l == 0) | (l > k*k))[o].sum(); a[2] += (l == 0)[o].sum()
            a[3] += ro[o].sum(); a[4] += pr[o].sum()
    f = model_fail(np.array(samp, np.int64))
    print("%s: primes=%d fails=%d measured=%.3e model=%.3e model/measured=%.3f (+-%.3f)"
          % (lab, nq, nf, nf/nq, f.mean(), f.mean()/(nf/nq), f.mean()/(nf/nq)/math.sqrt(nf)))
    for k in KS:
        n, R, P, Rm, Pm = acc[k]
        print("  k=%3d rough %.4f/%.4f  prime %.4f/%.4f  w %.4f/%.4f"
              % (k, R/n, Rm/n, P/n, Pm/n, (R - P)/n, (Rm - Pm)/n))
