# Check of the martingale in the lower-tail lemma (Lemma "tail" of the paper).
# n has independent uniform residues modulo the primes <= L. A_1 = k <= H=L free of primes < z1;
# Z_m = S / prod_{z1<=p<=L}(1-1/p). Prints E[Z_m - Z_0] (should be 0: martingale) and
# E[(Z_m - Z_0)^2] against the expected value of the deterministic bound sigma^2 used in the proof
# (here with the exact sum over primes in place of the closed form).
import numpy as np, math
rng = np.random.default_rng(31)

def primes_upto(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** .5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

for L, z1 in [(200, 7), (400, 7), (400, 20)]:
    P = primes_upto(L); H = L; T = 100000
    ks = np.arange(1, H + 1); small = P[P < z1]; big = P[P >= z1]
    A = np.ones((T, H), bool)
    for p in small:
        r = rng.integers(0, p, T); A &= ((r[:, None] + ks[None, :]) % p != 0)
    A1 = A.sum(1).astype(float)
    Pi = np.prod(1 - 1 / big)
    sig2 = A1 * np.sum((H / big + 1) / big) / Pi ** 2
    for p in big:
        r = rng.integers(0, p, T); A &= ((r[:, None] + ks[None, :]) % p != 0)
    D = A.sum(1) / Pi - A1
    print(f"L={L} z1={z1}: E[Zm-Z0]={D.mean():.3f} (se {D.std()/math.sqrt(T):.3f}) "
          f"E[(Zm-Z0)^2]={np.mean(D**2):.1f} <= E[sigma^2]={sig2.mean():.1f}")
# Output of 24 Dec 2026:
# L=200 z1=7:  E[Zm-Z0]=-0.003 (se 0.021) E[(Zm-Z0)^2]=43.0 <= 3862.4
# L=400 z1=7:  E[Zm-Z0]=-0.052 (se 0.031) E[(Zm-Z0)^2]=99.1 <= 18680.8
# L=400 z1=20: E[Zm-Z0]=0.019 (se 0.019)  E[(Zm-Z0)^2]=37.7 <= 1059.4
