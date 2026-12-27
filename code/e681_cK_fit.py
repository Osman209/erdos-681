# Fits of log(1/c_2(K)) for odd K = 25..79, with c_2(K) computed exactly by e681_cK_dfs
# (compile it first: gcc -O3 -march=native -o e681_cK_dfs e681_cK_dfs.c -lm).
import subprocess, re, numpy as np
Ks = list(range(25, 80, 2)); cs = []
for K in Ks:
    out = subprocess.run(['./e681_cK_dfs', str(K)], capture_output=True, text=True).stdout
    cs.append(float(re.search(r'c=(\S+)', out).group(1)))
Ks = np.array(Ks, float); y = -np.log(cs)
for name, f in [('K', Ks), ('K/logK', Ks / np.log(Ks)), ('sqrtK', np.sqrt(Ks))]:
    A = np.vstack([f, np.ones_like(f)]).T; coef, *_ = np.linalg.lstsq(A, y, rcond=None)
    print('RESULT fit log(1/c) = %.4f*%s + %.3f   rms=%.4f' % (coef[0], name, coef[1], np.sqrt(np.mean((A @ coef - y) ** 2))))
b, _ = np.polyfit(np.log(Ks), np.log(y), 1); print('RESULT power fit exponent b=%.3f' % b)
# last run of this file as filed (26 Dec 2026, output verbatim):
# RESULT fit log(1/c) = 0.0984*K + 1.569   rms=0.0767
# RESULT fit log(1/c) = 0.5170*K/logK + -0.078   rms=0.0585
# RESULT fit log(1/c) = 1.3809*sqrtK + -3.147   rms=0.0884
# RESULT power fit exponent b=0.749
# The Monte Carlo check of K=51 is e681_cK_mc51.c (its output is recorded there).
