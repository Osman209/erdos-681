# Builds Papers I, II, III, IV from the combined paper erdos681_almost_all.tex.
# Blocks are taken by line range from the combined file; references to labels that live in
# another paper are rewritten as "I.n", "II.n", "III.n" (Theorem I.4 = Theorem 4 of Paper I);
# each paper gets only the bibliography entries it cites, plus the companion papers.
# Run from paper/:  python3 split/build_split.py
import re, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import display_math

SRC = 'erdos681_almost_all.tex'
L = open(SRC).read().split('\n')
def lines(a, b):            # 1-based inclusive
    return '\n'.join(L[a-1:b])
def line(a): return L[a-1]

def find(prefix, start=1):
    for i in range(start, len(L)+1):
        if L[i-1].startswith(prefix): return i
    sys.exit('marker not found: ' + prefix)
def env_end(label, env):
    i = find(r'\begin{%s}\label{%s}' % (env, label))
    return find(r'\end{%s}' % env, i)
def block(label, env='theorem'):
    return find(r'\begin{%s}\label{%s}' % (env, label)), env_end(label, env)

preamble_end = find(r'\title{') - 1
PRE = lines(1, preamble_end)
bib_start = next(i for i, l in enumerate(L, 1) if l.startswith(r'\begin{thebibliography}'))
bib_end = next(i for i, l in enumerate(L, 1) if l.startswith(r'\end{thebibliography}'))
BIB = {}
order = []
for l in L[bib_start:bib_end-1]:
    m = re.match(r'\\bibitem\{([^}]*)\}', l)
    if m: BIB[m.group(1)] = l; order.append(m.group(1))

TITLES = {
 'I':   'Erd\\H{o}s Problem 681, I: density zero and moments of reduced residues',
 'II':  'Erd\\H{o}s Problem 681, II: lower tails for reduced residues and the rate at $\\theta=1$',
 'III': 'Erd\\H{o}s Problem 681, III: a stretched-exponential rate',
 'IV':  'Erd\\H{o}s Problem 681, IV: infinitely many exceptions for exponential thresholds',
}
COMPANION = {
 'PI':   r'\bibitem{PI} M.~Osman, ' + TITLES['I'] + r', working draft, 27 December 2026 (Paper I).',
 'PII':  r'\bibitem{PII} M.~Osman, ' + TITLES['II'] + r', working draft, 27 December 2026 (Paper II).',
 'PIII': r'\bibitem{PIII} M.~Osman, ' + TITLES['III'] + r', working draft, 27 December 2026 (Paper III).',
 'PIV':  r'\bibitem{PIV} M.~Osman, ' + TITLES['IV'] + r', working draft, 27 December 2026 (Paper IV).',
}

def item(title):
    i = next(i for i, l in enumerate(L, 1) if l.startswith(r'\item \textbf{' + title))
    return line(i)

AI = r'''\section*{AI assistance}
Parts of this work were developed with the help of AI assistants (ChatGPT and Claude), used for discussion, literature search, checking of arguments and computation. Meta AI was used subsequently to review later drafts. The author checked the statements and proofs and is responsible for any error.

\bigskip
\noindent Contact: \texttt{mohamedosmannn2999@gmail.com}
'''

def head(key, abstract):
    return PRE + '\n' + r'\title{' + TITLES[key] + '}\n' + r'\author{Mohamed Osman\\Independent Researcher}' + '\n' + \
        r'\date{Working draft, 27 December 2026 --- not yet reviewed}' + '\n' + r'\begin{document}' + '\n' + r'\maketitle' + '\n\n' + \
        r'\begin{abstract}' + '\n' + abstract + '\n' + r'\end{abstract}' + '\n\n'

# ---------------------------------------------------------------- shorter text for the split papers
# The combined paper keeps all the prose; the split papers drop numerical asides, repeated
# explanations and self-assessments. Each rule must match exactly once, or the build stops.
def apply_rules(text, rules, key):
    for r in rules:
        kind = r[0]
        if kind == 'remark':      # drop a remark that starts with this text
            pat = re.compile(r'\\begin\{remark\}\n' + re.escape(r[1]) + r'.*?\n\\end\{remark\}\n?', re.S)
        elif kind == 'par':       # drop a paragraph (one source line) that starts with this text
            pat = re.compile(r'^' + re.escape(r[1]) + r'.*\n?', re.M)
        elif kind == 'cut':       # inside the line starting with r[1], delete from r[2] up to r[3] (inclusive) or to the end of the line
            line_pat = re.compile(r'^' + re.escape(r[1]) + r'.*$', re.M)
            ms = list(line_pat.finditer(text))
            if len(ms) != 1: sys.exit('%s: cut rule matches %d lines: %s' % (key, len(ms), r[1][:50]))
            ln = ms[0].group(0); i = ln.find(r[2])
            if i < 0: sys.exit('%s: cut start not found: %s' % (key, r[2][:50]))
            j = len(ln) if r[3] is None else ln.find(r[3], i) + len(r[3])
            if r[3] is not None and j < len(r[3]): sys.exit('%s: cut end not found: %s' % (key, r[3][:50]))
            new = ln[:i] + (r[4] if len(r) > 4 else '') + ln[j:]
            text = text[:ms[0].start()] + new + text[ms[0].end():]
            continue
        elif kind == 'sub':
            if text.count(r[1]) != 1: sys.exit('%s: sub matches %d times: %s' % (key, text.count(r[1]), r[1][:50]))
            text = text.replace(r[1], r[2]); continue
        ms = pat.findall(text)
        if len(ms) != 1: sys.exit('%s: %s rule matches %d times: %s' % (key, kind, len(ms), r[1][:50]))
        text = pat.sub('', text)
    return text

NUMNOTE = r"Numerical checks of several statements are in the accompanying code; no proof uses them."

RULES_I = [
 ('remark', 'Both cases lose only a power of $\\log X$ per step'),
 ('cut', 'The proof gives more than the statement', ' (The statement of Theorem', None),
 ('remark', 'As in Section~\\ref{sec:pthm3}, the proof finds'),
 ('cut', 'For example, let $g(k)=\\log3$', ' (Brute force over the classes', 'in the second.)'),
 ('remark', 'Problem 681 itself uses the threshold $k^2$'),
]
RULES_II = [
 ('cut', 'The Brun--Hooley inequality is used in the form displayed above', ' In the periodic model a simulation', None),
 ('par', 'A numerical check of the conditional bound'),
 ('par', 'A numerical check (script \\path{e681_tail_martingale_check.py}'),
 ('cut', 'The case $\\varepsilon<20/67$ rests only on', ' A numerical search over the block parameters', 'stop near there.'),
 ('cut', 'The case $\\varepsilon<20/67$ rests only on', '; the measured tails', None, '.'),
]
RULES_III = [
 ('sub', [l for l in open(SRC).read().split('\n') if l.startswith('Theorem~\\ref{thm9} contains Theorems~\\ref{thm} and~\\ref{thm2}; their proofs are kept.')][0],
  r"Theorem~\ref{thm9} contains Theorems~\ref{thm} and~\ref{thm2}. The first proof gives the exponent $1/160$, the second the first statement of Theorem~\ref{thm9}. Both proofs have been checked once."),
 ('sub', [l for l in open(SRC).read().split('\n') if l.startswith('Theorem~\\ref{thm10} contains Theorem~\\ref{thm4}, whose proof is kept.')][0],
  r"Theorem~\ref{thm10} contains Theorem~\ref{thm4}. The proof has been checked once."),
]
RULES_IV = [
 ('cut', 'The class $n\\equiv1\\pmod P$ works because', ' A brute-force check (script', '\\cdot7$.'),
 ('cut', 'The value $(\\log3)/3$ is where', ' A brute-force count (script', None),
]


# ---------------------------------------------------------------- Paper I
absI = (r"Erd\H{o}s Problem 681 asks whether every large $n$ has some $k$ with $n+k$ composite and $p(n+k)>k^2$, where $p(m)$ is the least prime factor of $m$. We do not settle it. For every fixed $d$, the number $E_d(X)$ of $n\le X$ with no $k$ such that $n+k$ is composite and $p(n+k)>k^d$ is $o(X/\log X)$, and in fact $O(X/(\log X)^A)$ for every $A$. The same holds for the stronger condition $p(n+k)>e^{k^\theta}$ for every $\theta<1$. For the thresholds $e^{k^\theta}$ the exceptions have density zero for $\theta\le1$ and positive lower density for $\theta>1$, and for a general nondecreasing threshold $e^{g(k)}$ they have a natural density, which (for $g(k)\ge k\log2$) is positive exactly when $\sum1/g(k)$ converges. The tools are the prime number theorem in progressions to a fixed modulus, the Montgomery--Vaughan moments of reduced residues, which the fundamental lemma carries over to the integers, and a second moment in a periodic model. This is the first of four papers; the second gives lower tails for reduced residues, the third stronger rates, and the fourth lower bounds.")
introI = '\n'.join([
 r'\section{The statement}\label{sec:statement}', '',
 lines(find('Let $p(m)$ denote the least prime factor of $m$, and fix'), env_end('thm6','theorem')), '',
 r"So the exceptional set has density zero for $\theta\le1$ (with every power of $\log X$ saved when $\theta<1$) and positive lower density for $\theta>1$. Paper~II~\cite{PII} shows that at $\theta=1$ a power of $\log X$ is still saved.", '',
 lines(find(r'The proofs of Theorems~\ref{thm5} and~\ref{thm6} use'), env_end('thm8','theorem')), '',
 r"Paper~II~\cite{PII} proves lower tails for reduced residues in short intervals, Paper~III~\cite{PIII} uses them to improve Theorems~\ref{thm2} and~\ref{thm4} to stretched-exponential savings, and Paper~IV~\cite{PIV} shows that the exceptional set for the threshold $e^k$ is infinite. None of these results shows that the exceptional set for the threshold $k^d$ is finite. Results of the other papers are cited as Theorem~II.2 and so on, meaning Theorem~2 of Paper~II.", '',
 r"Theorem~\ref{thm} is proved in Sections~\ref{sec:step1}--\ref{sec:step4} with elementary tools, and Section~\ref{sec:step5} adds a rate. Theorems~\ref{thm2}, \ref{thm3} and~\ref{thm4} are proved in Sections~\ref{sec:pthm2}--\ref{sec:pthm4} with the Montgomery--Vaughan moments, the moment estimate of Gafni and Tao, and the fundamental lemma. Theorems~\ref{thm5}, \ref{thm6} and~\ref{thm8} are proved in Section~\ref{sec:theta1}, and Section~\ref{sec:small} gives exact values for small parameters. " + NUMNOTE, ''])
relI = r"The closest work found is Gafni and Tao~\cite{GaT}, who prove for the neighbouring Problem 682 that almost all prime gaps contain a rough number, with at most $O(X/\log^2X)$ exceptional gaps $(p_n,p_{n+1})$, $p_n\in[X,2X]$; their moment method is the source of the approach of Theorems~\ref{thm2}--\ref{thm4}. Gorodetsky~\cite{Go} proves an asymptotic for the variance of integers without small prime factors in short intervals, and U\u{g}urdo\u{g}an~\cite{MC} uses Montgomery--Vaughan moments for rough numbers in prime gaps. No source was found that carries all fixed moments over to the integers in the range of Lemma~\ref{transfer}; the step may well be known to specialists. For Problem 681 itself, J.~Wilder's repository~\cite{Wi} contains unrefereed sketches of $B(X)=o(\pi(X))$ and $B(X)\ll X\log\log X/\log^2X$ for the number $B(X)$ of bad primes in $(X,2X]$, Y.~Yu~\cite{Yu} states bounds for the density $d_K$ (which is $c_2(K)$ here), and the report~\cite{J} gives only the trivial bound $E_2(X)\ll X/\log X$. In the author's reading, the new part of this paper is the transfer of the moment method of~\cite{GaT} to the windows $n+k$ with every power of $\log X$ saved, the transfer of the Montgomery--Vaughan moments to the integers (Lemma~\ref{transfer}), and the density results of Theorems~\ref{thm5}, \ref{thm6} and~\ref{thm8}."
bodyI = '\n'.join([lines(find(r'\section{Step 1'), find(r'\emph{Proof of Theorem~\ref{thm11}') - 1), '', lines(find(r'\section{Small cases'), find(r'\section{What stays open') - 1), '',
 r'\section{Related work}\label{sec:remarksI}', '', relI, ''])
paperI = apply_rules(head('I', absI) + introI + '\n' + bodyI, RULES_I, 'I')

# ---------------------------------------------------------------- Paper II
NOTATION = r"For Erd\H{o}s Problem 681~\cite{B} we keep the notation of Paper~I~\cite{PI}. Let $p(m)$ denote the least prime factor of $m$ and fix $d>0$. Call $n$ \emph{$d$-good} if there is $k\ge1$ with $n+k$ composite and $p(n+k)>k^d$. For a nondecreasing $g:\mathbb N\to[0,\infty)$ let $E_g(X)$ be the number of $n\le X$ for which no $k\ge1$ has $n+k$ composite and $p(n+k)>e^{g(k)}$, and write $E_d$, $E^{\exp}_\theta$ and $E^{\mathrm{lin}}_c$ for $E_g$ with $g(k)=d\log k$, $k^\theta$ and $ck$; so $E_d(X)$ counts the $n\le X$ that are not $d$-good. Paper~I shows that $E_d(X)\ll X/(\log X)^A$ for every $A$ (Theorem~I.2), that the same holds for $E^{\exp}_\theta(X)$ with $\theta<1$ (Theorem~I.4), and that $E^{\exp}_1(X)=o(X)$ (Theorem~I.5)."
absII = (r"We continue Paper~I on Erd\H{o}s Problem 681, which asks whether every large $n$ has some $k$ with $n+k$ composite and $p(n+k)>k^2$, $p(m)$ being the least prime factor of $m$. Let $S$ be the number of reduced residues modulo $\prod_{p\le H}p$ in an interval of $H$ integers at a random shift. We prove a stretched-exponential lower tail for $S$, $\Pr(S\le\vartheta\lambda)\le\exp(-cH^{\varepsilon})$ for every $\varepsilon<1/2$, where $\lambda$ is the mean. For the density $c_d(K)$ of the classes with no witness $k\le K$ this gives $c_d(K)\le\exp(-K^{1/2-o(1)})$, and, following a construction of Yu, $c_2(K)\ge\exp(-CK(\log\log K)^2/((\log K)^2\log\log\log K))$; we also show that the moments of $S$ of order $H^{\alpha}$ are of the order of $\lambda$, so that Gaussian moment bounds fail from that order on. With a periodic model, negative association and the Brun--Hooley sieve of Ford and Halberstam, we prove that the number of $n\le X$ with no $k$ such that $n+k$ is composite and $p(n+k)>e^{ck}$ is $O(X(\log X)^{-e^{-\gamma}/c+\varepsilon})$, with one or two more factors $(\log X)^{-1}$ for $c<\log2$. Paper~III uses the lower tails for Problem 681 itself.")
introII = '\n'.join([
 r'\section{The statement}\label{sec:statementII}', '',
 NOTATION + r" Results of the other papers are cited as Theorem~I.2, Theorem~III.1 and so on, meaning Theorem~2 of Paper~I.", '',
 r"At $\theta=1$ a power of $\log X$ is still saved:", '',
 lines(*block('thm7')), '',
 r"Theorem~\ref{thm7} is proved in Section~\ref{sec:pthm7}. Section~\ref{sec:tail} proves the lower tails for reduced residues (Lemmas~\ref{tail}--\ref{tail3}) and Proposition~\ref{propdK} on the density $c_d(K)$ of Paper~I. Paper~III~\cite{PIII} uses these tails for the exceptions of Problem 681 itself, and Paper~IV~\cite{PIV} gives lower bounds for the exponential thresholds. " + NUMNOTE, ''])
remII = r"The exponent of the lower tail is limited by the first step of Lemmas~\ref{tail}--\ref{tail3}: the linear sieve gives a lower bound of the expected order for every interval only below $z_1=H^{1/2}$, and such a bound for every interval with $z_1=H^{1/2+\delta}$ would improve the exponent $2$ in Iwaniec's bound $j(m)\ll(\omega(m)\log\omega(m))^2$ for Jacobsthal's function~\cite{Iw,Va}. In the author's reading the variance of the martingale is not the obstacle, since the large sieve bounds it for every realization. In the author's reading, the new part of this paper is the stretched-exponential lower tails of Lemmas~\ref{tail}--\ref{tail3}, the upper bound for $c_d(K)$ in Proposition~\ref{propdK}(a), and Theorem~\ref{thm7}."
bodyII = '\n'.join([lines(find(r'\section{A rate at'), find(r'\section{Proof of Theorem~\ref{thm9}}') - 1), '', r'\section{Remarks}\label{sec:remarksII}', '', remII, ''])
paperII = apply_rules(head('II', absII) + introII + '\n' + bodyII, RULES_II, 'II')

# ---------------------------------------------------------------- Paper III
absIII = (r"We continue Papers~I and~II on Erd\H{o}s Problem 681, which asks whether every large $n$ has some $k$ with $n+k$ composite and $p(n+k)>k^2$, $p(m)$ being the least prime factor of $m$. With the lower tails for reduced residues of Paper~II, Bonferroni's inequalities with weights, the Brun--Hooley sieve in the explicit form of Ford and Halberstam and negative association, we prove that for every fixed $d$ the number of $n\le X$ with no $k$ such that $n+k$ is composite and $p(n+k)>k^d$ is $O_d\bigl(X\exp(-c_d\log X/\log\log X)\bigr)$. More precisely, all $n\in[X,2X)$ outside such a set have at least $aL/\log L$ such $k$ in $(L/2,L]$, for a window of length $L=(\delta\log X/\log\log X)^{1/\varepsilon}$ with any $\varepsilon<1/2$. For the condition $p(n+k)>e^{k^\theta}$ with $\theta<1$ the bound is $O(X\exp(-(\log X)^{c}))$, and $O(X\exp(-c_\theta(\log X)^{1-\theta}))$ when $1/2<\theta<1$.")
introIII = '\n'.join([
 r'\section{The statement}\label{sec:statementIII}', '',
 NOTATION + r" Results of Papers~I and~II~\cite{PII} are cited as Theorem~I.2, Lemma~II.4 and so on, meaning Theorem~2 of Paper~I.", '',
 r"Lower-tail estimates for reduced residues in short intervals (Lemmas~\ref{tail}--\ref{tail3}) let the method of Theorem~\ref{thm7} go back to Problem 681 itself, with a much stronger saving than Theorem~I.2:", '',
 lines(*block('thm9')), '',
 r"The same method improves Theorem~I.4 from a power of $\log X$ to a stretched exponential.", '',
 lines(*block('thm10')), '',
 r"Theorems~\ref{thm9} and~\ref{thm10} are proved in Sections~\ref{sec:pthm9} and~\ref{sec:pthm10}; they contain Theorems~I.1, I.2 and~I.4. Section~\ref{sec:census} reports an exact count of the exceptions up to $2\cdot10^{13}$ and compares it with a heuristic model; it is a measurement, and no proof uses it.", ''])
remIII = r"Theorem~\ref{thm9} does not reach $E_d(X)\ll X^{1-\delta}$: the windows used have length a power of $\log X$, and the transfer needs $z^{O(L^{\varepsilon})}$ to be at most a small power of $X$. In the author's reading, the new part of this paper is the bounds of Theorems~\ref{thm9} and~\ref{thm10}, with the count of witnesses, which combine the lower tails of Paper~II with weighted Bonferroni inequalities and the Brun--Hooley sieve."
bodyIII = '\n'.join([lines(find(r'\section{Proof of Theorem~\ref{thm9}}'), find(r'\section{Small cases') - 1), '', r'\section{Remarks}\label{sec:remarksIII}', '', remIII, ''])
paperIII = apply_rules(head('III', absIII) + introIII + '\n' + bodyIII, RULES_III, 'III')

# ---------------------------------------------------------------- Paper IV
absIV = (r"Erd\H{o}s Problem 681 asks whether every large $n$ has some $k$ with $n+k$ composite and $p(n+k)>k^2$, where $p(m)$ is the least prime factor of $m$. Papers~I--III show that the exceptions are rare. Here we look at the thresholds $e^{g(k)}$ in place of $k^2$ and show that the exceptions can be infinite in number: at least $X^{1/2-o(1)}$ up to $X$ for $g(k)=k$, at least $X^{1-o(1)}$ for $g(k)=ck$ with $c\ge(\log3)/3$ and for thresholds as small as $\exp(k/(\log k)^a)$ with $a<1$, and infinitely many down to $g(k)=A\,k\log_2k/(\log k\log_3k)$ with a large constant $A$. The constructions are one explicit residue class, the Erd\H{o}s--Rankin construction with the quantitative form of Linnik's theorem, and the construction of Ford, Green, Konyagin, Maynard and Tao, adapted to avoid the class of $n+1$. Below $c=(\log3)/3$ the exceptions are tied to primes: for $c<(\log2)/2$ there is at most one, and for $(\log2)/2\le c<(\log3)/3$ every exception $n\ge2$ has $n+1$ and $n+3$ prime. We also record a conditional statement: composite numbers with a large least prime factor in short intervals would give Problem 681 for every exponent.")
introIV = '\n'.join([
 r'\section{The statement}\label{sec:statementIV}', '',
 r"For Erd\H{o}s Problem 681~\cite{B} we keep the notation of Paper~I~\cite{PI}. Let $p(m)$ denote the least prime factor of $m$. For a nondecreasing $g:\mathbb N\to[0,\infty)$ let $E_g(X)$ be the number of $n\le X$ for which no $k\ge1$ has $n+k$ composite and $p(n+k)>e^{g(k)}$, and write $E^{\exp}_\theta$ and $E^{\mathrm{lin}}_c$ for $E_g$ with $g(k)=k^\theta$ and $g(k)=ck$. Paper~I shows that $E_g(X)=o(X)$ when $\sum_k1/g(k)$ diverges, and that $E_g(X)$ has positive lower density when $g(k)\ge k\log2$ and $\sum_k1/g(k)$ converges (Theorem~I.7); Papers~I--III~\cite{PII,PIII} give upper bounds for Problem 681 itself. Results of Papers~I--III are cited as Theorem~I.5, Theorem~II.1 and so on, meaning Theorem~5 of Paper~I.", '',
 lines(find(r'At $\theta=1$ the exceptional set has density zero'), env_end('cor15','corollary')), '',
 r"Theorem~\ref{thm11} is proved in Section~\ref{sec:proofsIV} with one residue class and no sieve, and the other results right after it; Section~\ref{sec:open} records a conditional statement and what stays open. " + NUMNOTE, ''])
openIV = r"None of the results of Papers~I--IV shows that the exceptional set for the threshold $k^d$ is finite. Theorem~\ref{thm11} shows that the size of the threshold matters: for $e^{k}$ the exceptional set is infinite, so a proof of finiteness must use the size of $k^d$. For the thresholds $e^{ck}$ the range $(\log2)/2\le c<(\log3)/3$ contains the twin prime problem (Theorem~\ref{thm12}). Going below the thresholds of Corollary~\ref{cor15} with a single residue class would need longer gaps between primes than are known, and below $g(K)\asymp K^{1/2}$ Iwaniec's bound~\cite{Iw} rules it out. In the author's reading, the new part of this paper is the explicit class of Theorem~\ref{thm11}, the split of the thresholds $e^{ck}$ in Theorems~\ref{thm12} and~\ref{thm13}, and the use of the construction of~\cite{FGKMT} in Theorem~\ref{thm14} and Corollary~\ref{cor15}."
bodyIV = '\n'.join([r'\section{Proofs}\label{sec:proofsIV}', '', lines(find(r'\emph{Proof of Theorem~\ref{thm11}'), find(r'\section{A rate at') - 1), '',
 line(find(r'\section{What stays open')), '', lines(find('The question for a single $n$'), find(r'\begin{itemize}', find(r'\section{What stays open')) - 1), openIV, ''])
paperIV = apply_rules(head('IV', absIV) + introIV + '\n' + bodyIV, RULES_IV, 'IV')


# ---------------------------------------------------------------- numbering and cross references
def numbering(text):
    lab = {}; n = 0; sec = 0
    for m in re.finditer(r'\\begin\{(theorem|lemma|corollary|proposition)\}(\\label\{([^}]*)\})?|\\section\{.*?\}\\label\{([^}]*)\}', text):
        if m.group(1):
            n += 1
            if m.group(3): lab[m.group(3)] = n
        else:
            sec += 1; lab[m.group(4)] = sec
    return lab
papers = {'I': paperI, 'II': paperII, 'III': paperIII, 'IV': paperIV}
nums = {k: numbering(v) for k, v in papers.items()}
owner = {}
for k, d in nums.items():
    for lab in d:
        if lab in owner and not lab.startswith('sec:'): sys.exit('label in two papers: ' + lab)
        owner.setdefault(lab, k)
# labels of the combined paper that no split paper defines
comb = set(re.findall(r'\\label\{([^}]*)\}', '\n'.join(L)))
missing = sorted(l for l in comb if l not in owner)
print('labels of the combined paper not in any split paper:', missing)

def fixrefs(key, text):
    loc = nums[key]
    def rep(m):
        lab = m.group(1)
        if lab in loc: return m.group(0)
        if lab not in owner: sys.exit('unknown label ' + lab + ' in paper ' + key)
        return '%s.%d' % (owner[lab], nums[owner[lab]][lab])
    return re.sub(r'\\ref\{([^}]*)\}', rep, text)

for key in papers:
    t = fixrefs(key, papers[key])
    cited = set()
    for c in re.findall(r'\\cite(?:\[[^\]]*\])?\{([^}]*)\}', t):
        cited.update(x.strip() for x in c.split(','))
    unknown = cited - set(BIB) - set(COMPANION)
    if unknown: sys.exit('unknown citations %s in %s' % (unknown, key))
    bib = [BIB[k] for k in order if k in cited] + [COMPANION[k] for k in ('PI', 'PII', 'PIII', 'PIV') if k in cited]
    t += '\n' + r'\begin{thebibliography}{9}' + '\n' + '\n'.join(bib) + '\n' + r'\end{thebibliography}' + '\n\n' + AI + '\n' + r'\end{document}' + '\n'
    t = display_math.convert(t)[0]     # long formulas in the split-only text displayed too
    open('split/paper_%s.tex' % key, 'w').write(t)
    print('paper', key, 'labels', len(nums[key]), 'citations', len(cited), 'bib entries', len(bib))
