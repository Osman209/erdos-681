#!/usr/bin/env python3
"""Release gate: run it after the last edit. Exits 1 on any failure.

COVERS: every file that README.md and code/README.md name exists; every script that a
paper cites with \\path{} is in code/; the DOI is the same everywhere it appears; version
and date agree between CITATION.cff and .zenodo.json; no LaTeX build files, compiled
programs or working files are in the tree.
"""
from pathlib import Path
import json, re, sys

ROOT = Path(__file__).resolve().parents[1]
bad = []

for doc in ("README.md", "code/README.md"):
    base = ROOT / Path(doc).parent
    for name in re.findall(r"`([A-Za-z0-9_./-]+\.(?:pdf|tex|py|c|md|js|cff|json))`", (ROOT / doc).read_text(encoding="utf-8")):
        if not ((base / name).exists() or (ROOT / name).exists() or (ROOT / "code" / name).exists()):
            bad.append("%s names a missing file: %s" % (doc, name))

for tex in ROOT.glob("papers/**/*.tex"):
    for name in re.findall(r"\\path\{([^}]*)\}", tex.read_text(encoding="utf-8")):
        if not (ROOT / "code" / name).exists():
            bad.append("%s cites a missing script: %s" % (tex.relative_to(ROOT), name))

cff = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
zen = json.loads((ROOT / ".zenodo.json").read_text(encoding="utf-8"))
v = re.search(r"^version: (.*)$", cff, re.M).group(1).strip()
dt = re.search(r"^date-released: (.*)$", cff, re.M).group(1).strip()
if v != zen.get("version"): bad.append("version differs: CITATION.cff %s, .zenodo.json %s" % (v, zen.get("version")))
if dt != zen.get("publication_date"): bad.append("date differs: CITATION.cff %s, .zenodo.json %s" % (dt, zen.get("publication_date")))
dois = set(re.findall(r"10\.5281/zenodo\.\d+", cff + json.dumps(zen) + (ROOT / "README.md").read_text(encoding="utf-8")
                      + (ROOT / "docs/index.html").read_text(encoding="utf-8")))
if len(dois) > 1: bad.append("more than one DOI: %s" % sorted(dois))

for p in ROOT.rglob("*"):
    if ".git" in p.parts or "node_modules" in p.parts: continue
    if p.suffix in (".aux", ".log", ".out", ".toc", ".exe", ".pyc") or p.name in ("e681_census", "e681_model") \
       or p.name.startswith(("REVIEW_", "NOTES_")) or p.name == "__pycache__":
        bad.append("working file in the tree: %s" % p.relative_to(ROOT))

for b in bad: print("FAIL", b)
print("audit:", "OK" if not bad else "%d failures" % len(bad))
sys.exit(1 if bad else 0)
