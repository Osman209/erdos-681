#!/usr/bin/env python3
"""Write one Zenodo DOI into every place in the repository that carries it.

COVERS the DOI, which appears in CITATION.cff, .zenodo.json, README.md and docs/index.html
and must not drift between them. Write the CONCEPT DOI (it always resolves to the newest
version), not a version DOI.

    python3 code/set_doi.py 10.5281/zenodo.NNNNNNNN
"""
from pathlib import Path
import json, re, sys

ROOT = Path(__file__).resolve().parents[1]
if len(sys.argv) != 2 or not re.fullmatch(r"10\.5281/zenodo\.\d+", sys.argv[1]):
    raise SystemExit("usage: python3 code/set_doi.py 10.5281/zenodo.NNNNNNNN")
doi = sys.argv[1]
changed = []

cff = ROOT / "CITATION.cff"
t = cff.read_text(encoding="utf-8")
n = re.sub(r"^doi: .*$", "doi: %s" % doi, t, count=1, flags=re.M) if re.search(r"^doi: ", t, re.M) \
    else re.sub(r"^version: ", "doi: %s\nversion: " % doi, t, count=1, flags=re.M)
if n != t: cff.write_text(n, encoding="utf-8"); changed.append("CITATION.cff")

zen = ROOT / ".zenodo.json"
d = json.loads(zen.read_text(encoding="utf-8"))
if d.get("doi") != doi:
    d["doi"] = doi
    zen.write_text(json.dumps(d, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"); changed.append(".zenodo.json")

readme = ROOT / "README.md"
t = readme.read_text(encoding="utf-8")
line = "DOI: [%s](https://doi.org/%s)\n" % (doi, doi)
n = re.sub(r"DOI: \[[^\]]*\]\(https://doi\.org/[^)]*\)\n", line, t, count=1) if "doi.org" in t \
    else t.replace("## Citation\n\n", "## Citation\n\n" + line + "\n", 1)
if n != t: readme.write_text(n, encoding="utf-8"); changed.append("README.md")

site = ROOT / "docs" / "index.html"
t = site.read_text(encoding="utf-8")
n = re.sub(r'<p class="doi">.*?</p>', '<p class="doi">DOI <a href="https://doi.org/%s">%s</a></p>' % (doi, doi), t, count=1)
if n != t: site.write_text(n, encoding="utf-8"); changed.append("docs/index.html")

print("changed:", ", ".join(changed) if changed else "nothing")
