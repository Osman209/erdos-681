# Check of the block bound L_j < 1.7 in the lower-tail lemma (Section 12) and of the
# explicit Mertens bounds (Rosser-Schoenfeld 1962, Theorem 7) in the form the paper uses.
import numpy as np, math
N = 10**8
s = np.ones(N + 1, bool); s[:2] = False
for p in range(2, int(N**.5) + 1):
    if s[p]: s[p*p::p] = False
P = np.nonzero(s)[0]
cum = np.concatenate([[0.0], np.cumsum(-np.log1p(-1.0 / P))])

def Lblock(y):  # -sum log(1-1/p) over primes in [y, y^2)
    a = np.searchsorted(P, y); b = np.searchsorted(P, y * y)
    return cum[b] - cum[a]

print("RESULT L(p<16) =", round(cum[np.searchsorted(P, 16)], 4))
ys = np.concatenate([P[(P >= 4) & (P < 10**4)], P[(P >= 3) & (P < 10**4)] + 1e-9, [4.0]])
vals = [Lblock(y) for y in ys]
i = int(np.argmax(vals)); print("RESULT max L, 4<=y<1e4:", round(vals[i], 4), "at y=", ys[i])
eg = math.exp(-0.5772156649015329)
xs = np.unique(np.concatenate([P, P - 1e-6]))[1:]
prod = np.exp(-cum[np.searchsorted(P, xs, side='right')])
lx = np.log(xs)
print("RESULT RS upper ok:", bool(np.all(prod < eg / lx * (1 + 1 / (2 * lx**2)))),
      " RS lower ok (x>=2):", bool(np.all(prod[xs >= 2] > eg / lx[xs >= 2] * (1 - 1 / lx[xs >= 2]**2))))
lg = math.log(4)
print("RESULT RS bound for y>=4:", round(math.log(2) + math.log((1 + 1/(2*lg**2)) / (1 - 1/(4*lg**2))), 4))
