# Turns long inline formulas into displayed ones, keeping each source line a single line
# (so the line-based rules of build_split.py still apply). Idempotent.
#   python3 split/display_math.py FILE.tex      (rewrites FILE in place, prints the count)
import re, sys

TALL = re.compile(r'\\(sum|prod|frac|tfrac|dfrac|binom|int|sqrt|Bigl|Bigr|biggl)')
SKIP_LINE = (r'\section', r'\bibitem', r'\title', r'\date', r'\author', r'\noindent\emph{This is the combined',
             r'\documentclass', r'\usepackage', r'\newtheorem', r'\theoremstyle')
OPEN_ENV = re.compile(r'^\\begin\{(gather\*|align\*|equation\*?|multline\*?|thebibliography|abstract)\}')

def wanted(span):
    return len(span) >= 40 or (len(span) >= 20 and TALL.search(span))

def convert_line(ln):
    out, i, n = [], 0, len(ln)
    brace = paren = 0
    count = 0
    while i < n:
        c = ln[i]
        if c == '\\' and i + 1 < n:
            if ln[i+1] == '[':                       # an existing display inside the line
                j = ln.find(r'\]', i)
                j = n if j < 0 else j + 2
                out.append(ln[i:j]); i = j; continue
            out.append(ln[i:i+2]); i += 2; continue
        if c == '$':
            j = i + 1
            while j < n and (ln[j] != '$' or ln[j-1] == '\\'):
                j += 1
            if j >= n:                               # unbalanced: leave the rest alone
                out.append(ln[i:]); break
            span = ln[i+1:j]
            prev = ln[i-1] if i else ' '
            k = j + 1
            punct = ''
            if k < n and ln[k] in ',.;:':
                punct = ln[k]; k += 1
            nxt = ln[k] if k < n else ' '
            if (wanted(span) and brace == 0 and paren == 0 and prev not in '-/$' and nxt not in '-)/$'):
                out.append(r'\[' + span + punct + r'\]')
                count += 1
                i = k
            else:
                out.append(ln[i:j+1]); i = j + 1
            continue
        if c == '{': brace += 1
        elif c == '}': brace = max(0, brace - 1)
        elif c == '(': paren += 1
        elif c == ')': paren = max(0, paren - 1)
        out.append(c); i += 1
    return ''.join(out), count

def convert(text):
    lines = text.split('\n')
    res, total, stack = [], 0, []
    for ln in lines:
        st = ln.strip()
        if stack:
            res.append(ln)
            if stack[-1] == 'display' and st == r'\]': stack.pop()
            elif stack[-1] != 'display' and st.startswith(r'\end{' + stack[-1] + '}'): stack.pop()
            continue
        if st == r'\[':
            stack.append('display'); res.append(ln); continue
        m = OPEN_ENV.match(st)
        if m:
            if not st.startswith(r'\end'): stack.append(m.group(1))
            res.append(ln); continue
        if st.startswith(SKIP_LINE) or '$' not in ln:
            res.append(ln); continue
        new, c = convert_line(ln)
        res.append(new); total += c
    return '\n'.join(res), total

if __name__ == '__main__':
    f = sys.argv[1]
    t, c = convert(open(f).read())
    open(f, 'w').write(t)
    print(f, 'displayed', c)
