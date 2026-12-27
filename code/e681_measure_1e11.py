# Erdos 681: direct measurement of exceptional primes q in random windows of [1e11, 1e12),
# compared with the no-fit model on a sample of the same primes, plus a slow independent
# check of the largest exception found. Needs e681_decades.py in the same folder
# (its definitions are reused). Runs in under a minute.
import numpy as np, math
src = open('e681_decades.py').read().split('li = lambda')[0]
exec(src)                      # PR, is_prime, model_fail, ...

P1e6 = PR[PR < 10**6 + 10]
def seg_lpf(A, L):
    lp = np.zeros(L, np.int32)
    for p in P1e6:
        p = int(p)
        if p*p >= A + L: break
        st = max(p*p, ((A + p - 1)//p)*p)
        sl = lp[st-A::p]; sl[sl == 0] = p; lp[st-A::p] = sl
    return lp                  # 0 = no factor below 1e6, i.e. prime (numbers < 1e12)

rng = np.random.default_rng(23); Lw = 10**7
nq = nf = 0; fails = []; sampq = []
for t in range(9):
    A = int(rng.integers(10**11, 10**12 - Lw - 2000))
    lp = seg_lpf(A, Lw + 2100)
    pos = np.nonzero(lp[:Lw] == 0)[0]; pos = pos[(A + pos) % 2 == 1]; q = A + pos
    alive = np.ones(len(q), bool)
    for k in range(3, 1002, 2):
        ia = np.nonzero(alive)[0]
        if len(ia) == 0: break
        l = lp[pos[ia] - 1 + k]
        alive[ia[(k**4 < q[ia] + k) & (l != 0) & (l > k*k)]] = False
    nq += len(q); nf += alive.sum(); fails += list(q[alive])
    sampq += list(rng.choice(q, 2500, replace=False))
    print("window %d: A=%.4e primes=%d fails=%d" % (t, A, len(q), alive.sum()))
f = model_fail(np.array(sampq, np.int64))
print("measured rate=%.3e (+-%.1e) from %d fails in %d primes; model on same windows=%.3e"
      % (nf/nq, math.sqrt(nf)/nq, nf, nq, f.mean()))

qmax = int(max(fails)); n = qmax - 1; valid = []; k = 1
while k**4 < n + k:            # slow check over every k, even ones included
    m = n + k
    if next((p for p in range(2, k*k + 1) if m % p == 0), None) is None and not is_prime(m):
        valid.append(k)
    k += 1
print("largest exception found:", qmax, "prime:", is_prime(qmax), "valid k:", valid)
