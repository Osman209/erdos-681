# Scripts

Every number quoted in the papers is printed by one of these scripts. The C programs that run for hours record their runs and outputs at the end of the file. A script marked *working note* is not quoted in the papers.

Python 3 with numpy and scipy (a few use sympy). Run each script from inside `code/`, because three of them read `e681_decades.py` from the same folder:

```
cd code
python3 e681_theta_critical.py
```

The census and the model are C with OpenMP:

```
gcc -O3 -march=native -fopenmp e681_census.c -o e681_census -lm
./e681_census --selftest
./e681_census 10000000000000 11000000000000 2 out.txt
gcc -O3 -march=native -fopenmp e681_model.c -o e681_model -lm
./e681_model 10000000000000 11000000000000 200000 10
```

On Windows (PowerShell, MinGW gcc) set the threads with `$env:OMP_NUM_THREADS=20` and run `.\e681_census.exe` with the same arguments.

`check_github_math.js` checks the mathematics in the Markdown files as GitHub renders it (`npm install katex` first; it refuses to run without file arguments). `set_doi.py` writes the Zenodo DOI into every file that carries it; see `RELEASING.md`.

Problem 681 itself (k^2 and k^d), the model and the measurements:

- `e681_residues.py`: failure rate of q = n+1 prime, split by q mod 3, 5, 7.
- `e681_offset_model.py`: the independent-offsets model with fitted w_k, split-half test.
- `e681_wk_derived.py`: the model with w_k derived (Mertens, Buchstab, Hardy-Littlewood), no fitted parameter.
- `e681_model_P0.py`: the same model with exact residues up to P0 = 47.
- `e681_model_1e9.py`: model against direct measurement in [1e9, 1e10).
- `e681_decades.py`: predicted number of exceptions per decade. Its definitions are reused by the next three.
- `e681_pairs_1e9.py`: two heights in [1e9, 1e10), and the pair-correlation test.
- `e681_measure_1e11.py`: direct measurement in windows of [1e11, 1e12), and an independent check of q = 914477596943.
- `e681_diagnose.py`: rough part and prime part of each offset, model against measurement.
- `e681_cK.py`: the exact values c_d(K) of the paper's section "Small cases".
- `e681_cK_dfs.c`: the same exact values by pruned inclusion-exclusion in C, for odd K up to 79 (working note, not quoted in the paper).
- `e681_cK_fit.py`: fits of log(1/c_2(K)) for K = 25..79 against K, K/log K and sqrt K (working note).
- `e681_cK_mc51.c`: Monte Carlo check of c_2(51) against the exact value (working note).
- `e681_census.c`: exact count of the exceptions of Problem 681 in a range [A,B) (segmented least-prime-factor sieve over the odd numbers, OpenMP), with a self-test against a direct check; run on a 20-thread machine for the ranges listed below. Its runs and outputs are recorded at the end of the file.
- Census results (in the paper, section "A census of the exceptions up to 2e13", and at the end of `e681_census.c`): 2,746,218 exceptions in [1e9,1e10), 2,605,262 in [1e10,1e11), 79,373 in [1e12,1e13), 701 in [1e13,2e13), largest found q = 19,996,062,097,909; measured/model ratios 1.06, 1.05, 0.92, 0.83. Measurements, not proofs.
- `e681_model.c`: the offset model of the exceptions, rebuilt (exact classes of q modulo the primes up to 47, independent offsets, Buchstab and Hardy-Littlewood weights), sampled over primes in a range; compared with the census and used for the predictions beyond 1e13. Runs and outputs at the end of the file.
- `e681_sieve_tail_is.c`: importance-sampled lower tail P(S <= lambda/2) of the interval sieve at level z = H (working note).
- `e681_sieve_tail_bands.c`: in the rare samples of the tail, which prime ranges make the deficit (working note).
- `e681_cK_halves.c`: exact c_2(K) against the probabilities b_L, b_R of closing each half of the offsets (working note).
- `e681_class_dispersion.c`: how evenly the sieve survivors spread over the classes mod p, by prime band (working note).
- `e681_class_mgf.c`: the per-prime mgf ratio of the class counts, against the Poisson value 1 (working note).
- `e681_deficit_spread.c`: in the rare samples, how the extra removal is spread over the primes (working note).
- `e681_class_upper_tail.c`: upper tail of the class counts mod p against Poisson, by the sieve parameter u (working note).
- `e681_ap_joint_tail.c`, `e681_ap_relative_corr.c`: the decoupling test for several residue classes mod primes near sqrt(H): joint upper tails and pairwise correlations (working notes).
- `e681_sieve_moments.c`: central moments of the survivor count against Gaussian moments, and the Markov bounds they give (working note).
- `e681_protection_cover.py`: greedy residue choices that meet all the protection conditions for the k^2 threshold (working note).
- `e681_exception_clustering.py`: exceptions up to 2e7, and whether an exception makes others just below it more likely (working note).
- `e681_generation_correlation.py`: whether closing the offsets k <= 8 makes the offsets 9 <= k < 64 harder to close (working note).
- `e681_mv_check.py`: exact Montgomery-Vaughan moments for small moduli (Theorem 2).
- `e681_hardest_cases.py`: the hardest n per decade below 1e7 and the factorisation of their good n+k.
- `e681_exponent_test.py`: the exponent c in k^c (c = 0.25, 0.5, 1, 2).

The exponential condition p(n+k) > e^{k^θ} (Theorems 3 to 7):

- `e681_exp_threshold.py`: failure rates for θ = 0.3, 0.45, 0.6 over n = q-1, q < 1e7 (remark after Theorem 3).
- `e681_theta_critical.py`: share of exceptions among all n, for θ = 0.8, 1, 1.5, in windows starting at 1e6 to 1e12 (remark after Theorem 6).
- `e681_theta_cK.py`: exact periodic-model share for θ = 1.5, K = 3, 4, 5.
- `e681_thm5_variance_check.py`: check of the variance inequalities of the proof of Theorem 5 in a small case.
- `e681_theta1_model_tail.py`: periodic model at θ = 1: P(N = 0), the mean and the relative variance for K = 6 to 18 (remark after Theorem 7).
- `e681_general_g_tail.py`: periodic model for the threshold exp(c k), c = 1, 2, against the general rate (road 2).
- `e681_reduced_residue_tail.py`: lower tail of reduced residues in an interval (road 3).
- `e681_tail_layers.py`: which prime ranges make the lower-tail events of reduced residues (road 3).
- `e681_tail_martingale_check.py`: martingale property and variance bound of the lower-tail lemma.
- `e681_theta1_na_check.py`: check of the conditional product bound of the lemma before Theorem 7.
- `e681_cover_density_small.py`: brute force of delta_{g,K} for the examples after Theorem 8(d).
- `e681_tail_block_mertens_check.py`: check of the block bound L_j < 1.7 and of the explicit Mertens bounds used in the lower-tail lemma.
- `e681_brun_hooley_constant.py`: search over the block parameters of Ford's Brun-Hooley lower bound (remark after the second lower-tail lemma).
- `e681_theta1_shift_class.py`: brute-force check of the class n = 1 mod 210 up to 1e7 (Theorem 11).
- `e681_ck_boundary.py`: exceptions for p(n+k) > e^{ck} up to 1e7 near c = log2/2 and log3/3, and the twin-pair check (Theorem 12).
- `e681_cover_cost_c.py`: greedy covering cost C_c(K)/K for the threshold e^{ck} (working note, not quoted in the paper).
- `e681_theta1_cover.py`: greedy residue covers for the threshold e^k; size of the modulus against X (working note, not quoted in the paper).
- `e681_greedy_interval.py`: greedy adversarial residues on an interval against the linear-sieve floor (working note, not quoted in the paper).
