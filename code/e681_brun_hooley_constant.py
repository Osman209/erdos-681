# Search over the block parameters alpha_j, l_j in the proof of Theorem 3.3 of Ford's sieve notes (2023),
# kappa = 1: f = 1 + sum alpha_j l_j, E' = sum (alpha_j/alpha_{j+1})^{1[l_j>0]} (log(alpha_j/alpha_{j+1}))^{l_j+1}/(l_j+1)!.
# The lower bound needs E' < 1; the sieving range is z^f. Ford's choice gives f = 3.348, E' = 0.998.
import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln
J = 20000; jj = np.arange(1, J + 1, dtype=float)
def fe(a, l):
    r = a[:-1] / a[1:]; lr = np.log(r); lj = l[:-1]
    E = np.sum(np.where(lj > 0, r, 1.0) * np.exp((lj + 1) * np.log(lr) - gammaln(lj + 2)))
    return 1 + np.sum(a[:-1] * lj), E
a = np.empty(J); a[0] = 1; a[1:] = 96 / (jj[1:] + 2.5)**3.5; l = np.full(J, 2); l[0] = 0
print("RESULT Ford's choice: f=%.4f E'=%.4f" % fe(a, l))
def build(x, m, l1, ltail):
    d = np.exp(x[:m-1]); B = np.exp(x[m-1]); C = 1.05 + np.exp(x[m])
    a = np.empty(J); a[0] = 1.0; a[1:m] = np.exp(-np.cumsum(d))
    k = jj[m:]; a[m:] = a[m-1] * ((m + B) / (k + B))**C
    l = np.full(J, ltail); l[0] = l1
    return a, l
res = []
for m in (3, 6, 10):
    for l1 in (0, 2):
        a0 = np.array([1.0] + [96 / (k + 2.5)**3.5 for k in range(2, m + 1)])
        x0 = np.concatenate([np.log(-np.diff(np.log(a0))), [np.log(2.5), np.log(3.5 - 1.05)]])
        obj = lambda x: (lambda f, E: f + 200 * max(0.0, E - 0.995))(*fe(*build(x, m, l1, 2)))
        r = minimize(obj, x0, method='Nelder-Mead', options={'maxiter': 20000, 'maxfev': 20000, 'xatol': 1e-7, 'fatol': 1e-9, 'adaptive': True})
        f, E = fe(*build(r.x, m, l1, 2)); res.append((f, E, m, l1))
        print("RESULT m=%d l1=%d: f=%.4f E'=%.4f" % (m, l1, f, E))
print("RESULT best f=%.4f (E'=%.4f) m=%d l1=%d" % min(res))
