# Erdős Problem 681

**Website: [osman209.github.io/erdos-681](https://osman209.github.io/erdos-681/)**

*Composite numbers with a large least prime factor just after n.*

Erdős Problem 681 asks whether every large $n$ has some $k$ with $n+k$ composite and $p(n+k) > k^2$, where $p(m)$ is the least prime factor of $m$. This repository does not settle it. It proves that the exceptions are rare: for every fixed $d$,

$$E_d(X) \ll_d X \exp\Bigl(-c_d \frac{\log X}{\log\log X}\Bigr),$$

where $E_d(X)$ counts the $n \le X$ with no $k$ such that $n+k$ is composite and $p(n+k) > k^d$.

> **Status.** Research draft, not peer reviewed. No priority is claimed. AI tools were used throughout the work and its review (see below). Every number quoted in the papers is printed by a script in `code/`.

**Start with the summary: [`papers/summary/erdos681_summary.pdf`](papers/summary/erdos681_summary.pdf)** (8 pages). It states the main results with their numbers in the four papers and gives one complete proof of the strongest bound.

---

## The question

For a nondecreasing $g$ let $E_g(X)$ be the number of $n \le X$ for which no $k \ge 1$ has $n+k$ composite and $p(n+k) > e^{g(k)}$. Problem 681 is the threshold $k^2$, that is $g(k) = 2\log k$, and it asks whether $E_g(X)$ is bounded. If $n+1$ is composite then $k = 1$ works, so every exception $n \ge 2$ has $n+1$ prime.

## The results

| threshold | result | paper |
|---|---|---|
| k^d, fixed d | at most X exp(-c log X / log log X) exceptions; outside such a set every n has at least aL/log L witnesses k in (L/2, L] | III.1 |
| e^(k^θ), θ < 1 | at most X exp(-(log X)^c), and X exp(-c (log X)^(1-θ)) when 1/2 < θ < 1 | III.2 |
| e^k | between X^(1/2-o(1)) and X (log X)^(-0.5614+ε); density zero but infinitely many | II.1, IV.1 |
| e^(ck) | at most 1 exception for c < (log 2)/2; every exception gives twin primes n+1, n+3 for c < (log 3)/3; at least X^(1-o(1)) for c ≥ (log 3)/3 | II.1, IV.2, IV.3 |
| e^(g(k)), general | density zero if the sum of 1/g(k) diverges; for g(k) ≥ k log 2 the density is positive exactly when it converges | I.5 to I.7 |
| below linear | at least X^(1-o(1)) exceptions when g(k) log k log_3 k / (k log_2 k) tends to infinity | IV.4, IV.5 |

The tools are moments of reduced residues in short intervals (Montgomery–Vaughan, Gafni–Tao), a stretched-exponential lower tail for reduced residues proved with a martingale (II.6), the Brun–Hooley sieve in the explicit form of Ford and Halberstam, and negative association.

An exact count of the exceptions for $k^2$ up to $2\cdot 10^{13}$ is reported as a measurement (III, Section 4): 701 exceptions in $[10^{13}, 2\cdot 10^{13})$, the largest at $q = n+1 = 19{,}996{,}062{,}097{,}909$. A heuristic model predicts about 141 more below $10^{14}$ and 0.4 in $[10^{14}, 10^{15})$. This is a model prediction, not a result.

## The papers

| file | content | pages |
|---|---|---|
| [`papers/summary/erdos681_summary.pdf`](papers/summary/erdos681_summary.pdf) | the main results and one complete proof of the strongest bound | 8 |
| [`papers/split/paper_I.pdf`](papers/split/paper_I.pdf) | I: density zero and moments of reduced residues | 16 |
| [`papers/split/paper_II.pdf`](papers/split/paper_II.pdf) | II: lower tails for reduced residues and the rate at θ = 1 | 21 |
| [`papers/split/paper_III.pdf`](papers/split/paper_III.pdf) | III: a stretched-exponential rate, and the census | 15 |
| [`papers/split/paper_IV.pdf`](papers/split/paper_IV.pdf) | IV: infinitely many exceptions for exponential thresholds | 8 |
| [`papers/erdos681_almost_all.pdf`](papers/erdos681_almost_all.pdf) | the four papers in one file, with one numbering | 56 |

The four papers are cut from the combined source `papers/erdos681_almost_all.tex` by `papers/split/build_split.py`, so the mathematics is the same in both.

## Contents

```
papers/              combined paper (LaTeX and PDF)
papers/split/        Papers I to IV, and the scripts that build them
papers/summary/      the summary
code/                every script whose output is quoted, see code/README.md
docs/                the GitHub Pages site and copies of the PDFs
```

## Rebuilding the papers

```
cd papers
pdflatex erdos681_almost_all.tex
pdflatex erdos681_almost_all.tex
python3 split/build_split.py
cd split
pdflatex paper_I.tex
pdflatex paper_I.tex
```

and the same for `paper_II` to `paper_IV` and for `papers/summary/erdos681_summary.tex`. `papers/split/display_math.py` puts long formulas on their own lines; `papers/split/build_split.py` runs it.

## Literature and priority

The moment method comes from Gafni and Tao (arXiv:2508.06463), who prove for the neighbouring Problem 682 that almost all prime gaps contain a rough number. J. Wilder's repository `jaredwilder/erdos681-large-prime-shifts` has unrefereed sketches of weaker bounds for the bad primes. Y. Yu (Zenodo 24733077 and 24766187; automated pipeline, not refereed) proves bounds for the density of witness-free classes, and the lower bound in Proposition II.7(c) follows Yu's construction. The papers list every source found; the results here may still be known or folklore.

## Status and the use of AI assistance

Nothing here has been reviewed by anyone else. The proofs of Theorems III.1, III.2, IV.3 and IV.4, and the single proof in the summary, have each been checked once by the author.

AI assistants were used as tools: ChatGPT (OpenAI) and Claude (Anthropic) for discussion, literature search, checking of arguments, computation and prose; Meta AI later to review drafts. The research direction and the responsibility for every claim are the author's. No statement in the papers rests on the assertion of a model: every number is printed by a script in `code/`.

## Licence

- Code: MIT, see [`LICENSE`](LICENSE).
- Papers and documentation: CC BY 4.0, see [`LICENSE-CONTENT`](LICENSE-CONTENT).

## Citation

DOI: [10.5281/zenodo.25675701](https://doi.org/10.5281/zenodo.25675701)

See [`CITATION.cff`](CITATION.cff).
