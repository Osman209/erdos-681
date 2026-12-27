# Erdos 681, Theorem 2 check: exact central moments of the number of reduced residues
# mod Q (Q = product of primes <= z) in the window (n, n+h], over all n mod Q, compared
# with the Montgomery-Vaughan shape m_{2s} << Q * lambda^s, lambda = h*phi(Q)/Q.
# Also the fraction of n with count <= lambda/2. Runs in a few seconds.
import numpy as np

def run(z):
    P = [p for p in range(2, z + 1) if all(p % d for d in range(2, int(p**.5) + 1))]
    Q = int(np.prod(P))
    cop = np.ones(Q, bool)
    for p in P: cop[::p] = False
    c = np.concatenate([[0], np.cumsum(cop)])
    c2 = np.concatenate([c, c[-1] + c[1:]])
    phi = cop.sum()
    for h in (8, 16, 32, 64, 128):
        S = c2[np.arange(Q) + h] - c2[np.arange(Q)]
        lam = h*phi/Q; dev = S - lam
        print("z=%d Q=%d h=%3d lambda=%.2f  m4/l^2=%.2f m6/l^3=%.2f m8/l^4=%.2f  P(S<=l/2)=%.2e"
              % (z, Q, h, lam, np.mean(dev**4)/lam**2, np.mean(dev**6)/lam**3,
                 np.mean(dev**8)/lam**4, np.mean(S <= lam/2)))

for z in (13, 17, 19):
    run(z)
