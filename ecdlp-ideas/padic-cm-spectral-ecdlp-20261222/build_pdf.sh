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
echo "wrote REPORT.pdf"
