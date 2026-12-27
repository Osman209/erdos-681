# Lower tail of the number S of reduced residues modulo prod_{p<=L} p in an interval of
# length L at a random shift (residues of the shift drawn independently and uniformly).
# This is the quantity whose tail decides road 3 (a much stronger bound for Problem 681).
import numpy as np
rng = np.random.default_rng(9)

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

for L in [25, 50, 100, 200, 400]:
    P = primes_upto(L); T = 200000 if L <= 200 else 100000
    surv = np.ones((T, L), bool); ks = np.arange(1, L + 1)
    for p in P:
        r = rng.integers(0, p, T)
        surv &= ((r[:, None] + ks[None, :]) % p != 0)
    S = surv.sum(1); lam = L * np.prod(1 - 1 / P)
    print(f"L={L}: lambda={lam:.2f} mean={S.mean():.2f} P(S<=lam/2)={np.mean(S<=lam/2):.2e} "
          f"P(S<=lam/3)={np.mean(S<=lam/3):.2e} P(S=0)={np.mean(S==0):.2e}")
# Output of 24 Dec 2026:
# L=25:  lambda=4.09  P(S<=lam/2)=6.50e-02 P(S<=lam/3)=6.24e-03 P(S=0)=1.50e-04
# L=50:  lambda=6.94  P(S<=lam/2)=7.40e-03 P(S<=lam/3)=7.70e-04 P(S=0)=0
# L=100: lambda=12.03 P(S<=lam/2)=1.68e-03 P(S<=lam/3)=3.00e-05 P(S=0)=0
# L=200: lambda=20.78 P(S<=lam/2)=3.00e-05 P(S<=lam/3)=0        P(S=0)=0
# L=400: lambda=37.23 P(S<=lam/2)=0 (of 1e5 samples)
