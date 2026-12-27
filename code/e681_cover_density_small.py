# Brute force of delta_{g,K} (Theorem 8(c),(d)): the proportion of n mod Q, Q = product of primes <= e^{g(K)},
# such that every k <= K has a prime p <= e^{g(k)} dividing n+k. Thresholds are given as integers T_k = e^{g(k)}.
import math
from sympy import primerange
def delta(T):
    P = list(primerange(2, T[-1] + 1)); Q = math.prod(P) if P else 1
    good = sum(1 for n in range(Q)
               if all(any((n + k) % p == 0 for p in P if p <= T[k - 1]) for k in range(1, len(T) + 1)))
    return good, Q
print("RESULT T=2,2      :", delta([2, 2]))        # (0, 2): offsets 1,2 cannot both be closed by 2
print("RESULT T=3,3,3    :", delta([3, 3, 3]))     # (1, 6): n = 1 mod 6 closes 1,2,3
print("RESULT T=3,3,3,3  :", delta([3, 3, 3, 3]))  # (0, 6)
