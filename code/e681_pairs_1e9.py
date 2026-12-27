# Erdos 681: model vs direct measurement at two heights inside [1e9, 1e10)
# (25 random windows of 1e6 in [1e9,2e9) and 25 in [5e9,1e10)), plus a test of
# conditional independence: for pairs of offsets that are both open (not closed by
# primes <= 47), the excess of P(both fail) over P(fail1)P(fail2) inside classes of
# q mod 15015 = 3*5*7*11*13. Needs e681_decades.py in the same folder. About 20 s.
import numpy as np, math
exec(open('e681_decades.py').read().split('li = lambda')[0])

P1e5 = PR[PR < 10**5 + 10]
def seg_lpf(A, L):
    lp = np.zeros(L, np.int32)
    for p in P1e5:
        p = int(p)
        if p*p >= A + L: break
        st = max(p*p, ((A + p - 1)//p)*p)
        sl = lp[st-A::p]; sl[sl == 0] = p; lp[st-A::p] = sl
    return lp

Ps = [int(p) for p in PR[1:] if p <= 47]
def closed47(q, k):
    c = np.zeros(len(q), bool)
    for p in Ps:
        if p <= k*k: c |= ((q - 1 + k) % p == 0)
    return c

pairs = [(3, 9), (5, 7), (9, 15), (3, 15)]
for lab, lo, hi, nw in (("[1e9,2e9)", 1e9, 2e9, 25), ("[5e9,1e10)", 5e9, 1e10, 25)):
    rng = np.random.default_rng(int(lo) % 1009); nq = nf = 0; samp = []
    pc = {pr: [0, 0, 0, 0.0] for pr in pairs}
    for t in range(nw):
        A = int(rng.integers(int(lo), int(hi) - 10**6 - 400))
        lp = seg_lpf(A, 10**6 + 400)
        pos = np.nonzero(lp[:10**6] == 0)[0]; pos = pos[(A + pos) % 2 == 1]; q = A + pos
        ok = np.zeros(len(q), bool); S = {}
        for k in range(3, 320, 2):
            l = lp[pos - 1 + k]; s = (k**4 < q + k) & (l != 0) & (l > k*k); ok |= s
            if k in (3, 5, 7, 9, 15): S[k] = s
        nq += len(q); nf += (~ok).sum(); samp += list(rng.choice(q, 2000, replace=False))
        code = q % 15015
        for a, b in pairs:
            o = ~closed47(q, a) & ~closed47(q, b)
            for c in np.unique(code[o]):
                s = o & (code == c); n = s.sum(); f1 = ~S[a][s]; f2 = ~S[b][s]
                pc[(a, b)][0] += n; pc[(a, b)][1] += f1.sum(); pc[(a, b)][2] += f2.sum()
                pc[(a, b)][3] += (f1 & f2).sum() - f1.sum()*f2.sum()/n
    f = model_fail(np.array(samp, np.int64))
    ratio = f.mean()/(nf/nq); err = ratio*math.sqrt(1/nf + (f.std()/f.mean())**2/len(f))
    print("%s: primes=%d fails=%d measured=%.5f model=%.5f model/measured=%.3f (+-%.3f)"
          % (lab, nq, nf, nf/nq, f.mean(), ratio, err))
    for pr, (n, f1, f2, ex) in pc.items():
        print("  pair %s: n=%d  excess of P(both fail)=%+.5f  relative %+.3f"
              % (pr, n, ex/n, ex/n/((f1/n)*(f2/n))))
