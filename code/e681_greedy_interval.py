# Greedy adversarial residues on an interval of H integers.
# For each prime p <= y = H^b (increasing order) remove the class mod p
# holding the most survivors; print survivors / (H * prod(1-1/p)) and the
# linear-sieve floor f(1/b) for comparison.
import numpy as np, math
from sympy import primerange

def f_lin(s):
    return 2 * math.exp(np.euler_gamma) * math.log(s - 1) / s if 2 <= s <= 4 else float('nan')

for H in [10**5, 10**6]:
    for b in [0.30, 0.40, 0.45, 0.50, 0.55, 0.60]:
        y = int(H**b)
        alive = np.ones(H, bool); V = 1.0
        for p in primerange(2, y + 1):
            idx = np.nonzero(alive)[0]
            c = np.bincount(idx % p, minlength=p)
            r = int(c.argmax()); alive[idx[idx % p == r]] = False; V *= 1 - 1 / p
        G = int(alive.sum())
        print("RESULT", H, b, G, round(G / (H * V), 3), round(f_lin(1 / b), 3))
