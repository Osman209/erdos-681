# Release procedure

## The DOI

The DOI is written inside the archive, so it has to exist before the archive does. Write the **concept DOI** (it always resolves to the newest version), never a version DOI.

The first release goes out without a DOI inside it. After Zenodo has minted the record, write its concept DOI everywhere with

```
python3 code/set_doi.py 10.5281/zenodo.NNNNNNNN
```

and every later release carries it.

## Order of operations

```
edit the combined paper  ->  python3 split/build_split.py (from papers/)
  ->  pdflatex every paper twice  ->  copy the PDFs to docs/papers/
  ->  bump version and date in CITATION.cff and .zenodo.json
  ->  node code/check_github_math.js README.md code/README.md RELEASING.md
  ->  python3 code/audit.py  ->  tag  ->  release  ->  check the Zenodo record
```

`audit.py` is the gate. Run it after the last edit, not before it.

## The four papers are generated

`papers/split/paper_I.tex` to `paper_IV.tex` are written by `papers/split/build_split.py` from `papers/erdos681_almost_all.tex`. Edit the combined paper, then rebuild; an edit made only in a split paper is lost at the next build. The abstracts, introductions and closing remarks of the split papers live in `build_split.py`.

## The site text is a separate copy

`docs/index.html` holds its own copy of the titles and results. Editing a paper does not change it.

## The maths checker must be given files

`code/check_github_math.js` refuses to run with no files. Install KaTeX first with `npm install katex` (on Windows `npm.cmd install katex`).
