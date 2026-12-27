# Check of the class n = 1 mod P_{K+1} (product of the primes <= K+1),
# K = floor((1/2) log 2X), for the threshold p(n+k) > e^k (theta = 1).
# For every such n <= X, n+k = k+1 mod p for p <= K+1, so each k <= K has a
# prime p | k+1, p <= k+1 <= e^k, dividing n+k; and k > K cannot help.
# Brute force with a smallest-prime-factor sieve: count the n in the class
# that are NOT exceptional (expected 0).
import numpy as np, math

X = 10**7
N = X + 64
spf = np.zeros(N + 1, np.int32)
for p in range(2, int(N**.5) + 1):
    if spf[p] == 0:
        s = spf[p*p::p]; s[s == 0] = p
idx = np.nonzero(spf == 0)[0]; spf[idx] = idx

def good(n, k):  # n+k composite with p(n+k) > e^k
    m = n + k
    return spf[m] != m and spf[m] > math.exp(k)

K = math.floor(0.5 * math.log(2 * X))
P = 1
for p in range(2, K + 2):
    if all(p % q for q in range(2, int(p**.5) + 1)):
        P *= p
cnt = bad = 0
for n in range(1 + P, X + 1, P):
    cnt += 1
    if any(good(n, k) for k in range(1, 60)):
        bad += 1
print("RESULT X=%d K=%d P_{K+1}=%d n=1 mod P up to X: %d, not exceptional: %d" % (X, K, P, cnt, bad))
# last run (25 Dec 2026, output verbatim): RESULT X=10000000 K=8 P_{K+1}=210 n=1 mod P up to X: 47619, not exceptional: 0
