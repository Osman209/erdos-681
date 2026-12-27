# Erdos 681 (k^2): for each decade below 1e7, the prime q = n+1 whose least good k is largest,
# and the factorisation of the good n+k. Shows that the hardest n need k right at the ceiling
# n^(1/4), where the good n+k is a product of two primes just above k^2 (close to sqrt(n+k)).
import numpy as np

N = 10**7 + 200
spf = np.zeros(N + 1, np.int32)
for p in range(2, int(N**.5) + 1):
    if spf[p] == 0:
        s = spf[p*p::p]; s[s == 0] = p
pr = np.nonzero(spf[2:] == 0)[0] + 2

for lo, hi in [(10**4, 10**5), (10**5, 10**6), (10**6, 10**7)]:
    best = (0, None)
    for q in pr[(pr >= lo) & (pr < hi)]:
        n = q - 1; k = 1
        while True:
            m = n + k
            if spf[m] and spf[m] > k * k: break
            if k**4 > m: k = None; break
            k += 1
        if k and k > best[0]: best = (k, q)
    k, q = best; m = q - 1 + k
    print(f"[{lo:.0e},{hi:.0e}): worst least k={k} at q={q}, n^(1/4)={(q-1)**0.25:.1f}, "
          f"n+k={m} = {spf[m]} * {m//spf[m]}, k^2={k*k}, sqrt(n+k)={m**0.5:.0f}")
# Output of 24 Dec 2026:
# [1e+04,1e+05): worst least k=17 at q=95461,   n^(1/4)=17.6, n+k=95477   = 307 * 311,   k^2=289
# [1e+05,1e+06): worst least k=31 at q=979541,  n^(1/4)=31.5, n+k=979571  = 967 * 1013,  k^2=961
# [1e+06,1e+07): worst least k=55 at q=9441979, n^(1/4)=55.4, n+k=9442033 = 3037 * 3109, k^2=3025
