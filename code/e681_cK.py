# Erdos 681 (exponent d, default 2): exact c_d(K) = density of reduced classes a mod M (M = product of primes <= K^d)
# for which no odd offset 3 <= k <= K is open, i.e. every k has a prime p <= k^d dividing a-1+k.
# Inclusion-exclusion over the set T of offsets required open:
#   c(K) = sum_T (-1)^|T| prod_p (1 - nu_p(T)/(p-1)),
# nu_p(T) = number of distinct nonzero classes (1-k) mod p over k in T with p <= k^d.
# Runs in under a second for K <= 25.
import itertools

def primes_upto(n):
    s = [True]*(n+1); s[0] = s[1] = False
    for i in range(2, int(n**.5) + 1):
        if s[i]: s[i*i::i] = [False]*len(s[i*i::i])
    return [i for i in range(n+1) if s[i]]

def cK(K, d=2):
    offs = list(range(3, K + 1, 2)); P = [p for p in primes_upto(int(K**d)) if p > 2]
    tot = 0.0
    for r in range(len(offs) + 1):
        for T in itertools.combinations(offs, r):
            pr = 1.0
            for p in P:
                cls = {(1 - k) % p for k in T if p <= k**d}; cls.discard(0)
                if cls: pr *= 1 - len(cls)/(p - 1)
                if pr == 0: break
            tot += (-1)**r * pr
    return tot

for K in range(3, 26, 2):
    print("d=2  c(%d) = %.6f" % (K, cK(K, 2)))
for K in (5, 9, 13, 17, 21, 25):
    print("d=3  c(%d) = %.6f" % (K, cK(K, 3)))
