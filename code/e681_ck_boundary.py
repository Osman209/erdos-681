# Threshold p(n+k) > e^{ck}: brute-force exceptions n in [2, 1e7] for c near
# log2/2 = 0.3466 and log3/3 = 0.3662, and a check that for c < log3/3 every
# exception has n+1 and n+3 both prime (a twin pair).
import numpy as np, math

N = 10**7; M = N + 60
spf = np.zeros(M + 1, np.int64)
for p in range(2, int(M**.5) + 1):
    if spf[p] == 0:
        s = spf[p*p::p]; s[s == 0] = p
idx = np.nonzero(spf == 0)[0]; spf[idx] = idx
isp = (spf == np.arange(M + 1)) & (np.arange(M + 1) >= 2)
n = np.arange(2, N + 1)
for c in [0.34, 0.35, 0.355, 0.36, 0.365, 0.37]:
    good = np.zeros(len(n), bool)
    for k in range(1, 60):
        m = n + k
        good |= (~isp[m]) & (spf[m] > math.exp(c * k))
    exc = n[~good]
    bad = exc[~(isp[exc + 1] & isp[exc + 3])]
    print("RESULT c=%.3f exceptions in [2,1e7]: %d, not twin (n+1,n+3): %d" % (c, len(exc), len(bad)))
twins = int(np.sum(isp[3:N + 2] & isp[5:N + 4]))
print("RESULT twin pairs (n+1, n+3) with n in [2,1e7]:", twins)
# last run (25 Dec 2026, output verbatim):
# RESULT c=0.340 exceptions in [2,1e7]: 0, not twin (n+1,n+3): 0
# RESULT c=0.350 exceptions in [2,1e7]: 20282, not twin (n+1,n+3): 0
# RESULT c=0.355 exceptions in [2,1e7]: 20707, not twin (n+1,n+3): 0
# RESULT c=0.360 exceptions in [2,1e7]: 21189, not twin (n+1,n+3): 0
# RESULT c=0.365 exceptions in [2,1e7]: 21622, not twin (n+1,n+3): 0
# RESULT c=0.370 exceptions in [2,1e7]: 74693, not twin (n+1,n+3): 51255
# RESULT twin pairs (n+1, n+3) with n in [2,1e7]: 58980
