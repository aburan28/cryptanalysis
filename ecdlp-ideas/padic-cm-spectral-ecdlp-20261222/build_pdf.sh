#!/usr/bin/env bash
# Build REPORT.pdf from REPORT.md (research-visuals: every report also leaves a PDF).
# Layout only: no number is computed here. Requires pandoc and the Python `typst` module.
set -euo pipefail
cd "$(dirname "$0")"
trap 'rm -f .report.typ' EXIT
pandoc REPORT.md -t typst -o .report.typ \
  --metadata title="Prime-field ECDLP without smoothness: p-adic / CM spectral reformulation"
python3 - .report.typ <<'PY'
import io, re, sys, typst
p = sys.argv[1]
s = io.open(p, encoding="utf-8").read()
s = re.sub(r"#strong\[Figure (\d)\.\]\s*", "", s)
s = """#set page(paper: "a4", margin: (x: 1.6cm, y: 1.9cm), numbering: "1")
#set text(size: 9.5pt, font: "DejaVu Sans")
#set raw(lang: none)
#show raw: set text(size: 8.2pt, font: "DejaVu Sans Mono")
#set par(justify: true)
#show figure.caption: set text(size: 8.6pt)
#show table: set text(size: 8.0pt)
#show table: set par(justify: false)
#show heading: set block(above: 1.1em, below: 0.6em)
#let blockquote(body) = block(inset: (left: 1em, y: 0.4em), stroke: (left: 1.5pt + luma(160)), body)
#let horizontalrule = line(length: 100%, stroke: 0.5pt + luma(160))
""" + s
io.open(p, "w", encoding="utf-8").write(s)
typst.compile(p, output="REPORT.pdf", root=".")
PY
# Record the sources the PDF was built from, so a reviewer can check that REPORT.pdf is in
# step with REPORT.md and the figure (research-visuals: the PDF is a rendering, not a source).
python3 - <<'PY'
import hashlib, io, re
def h(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
block = ("<!-- pdf-provenance:begin -->\n"
         "PDF provenance (written by `build_pdf.sh`; rebuild and recommit the PDF whenever these change):\n\n"
         f"- `REPORT.md` sha256 `{h('REPORT.md')}`\n"
         f"- `figures/reformulation.svg` sha256 `{h('figures/reformulation.svg')}`\n"
         f"- `REPORT.pdf` sha256 `{h('REPORT.pdf')}`\n"
         "<!-- pdf-provenance:end -->")
s = io.open("README.md", encoding="utf-8").read()
if "<!-- pdf-provenance:begin -->" in s:
    s = re.sub(r"<!-- pdf-provenance:begin -->.*?<!-- pdf-provenance:end -->", block, s, flags=re.S)
else:
    s = s.rstrip("\n") + "\n\n" + block + "\n"
io.open("README.md", "w", encoding="utf-8").write(s)
PY
echo "wrote REPORT.pdf and updated README.md provenance block"
