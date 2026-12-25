#!/usr/bin/env bash
# Build RESULT.pdf from RESULT.md (research-visuals). Layout only; no number is computed here.
set -euo pipefail
cd "$(dirname "$0")"
trap 'rm -f .report.typ' EXIT
python3 figures/make_figures.py
pandoc RESULT.md -t typst -o .report.typ --metadata title="ZS-5: measured dimension prefactor of one lattice Gaussian sum"
python3 - .report.typ <<'PY'
import io, sys, typst
p = sys.argv[1]
s = io.open(p, encoding="utf-8").read()
import re
s = re.sub(r"align: \(col, row\) => \((.*?)\)\.at\(col\),", r"align: (\1),", s)
s = """#set page(paper: "a4", margin: (x: 1.4cm, y: 1.7cm), numbering: "1")
#set text(size: 8.6pt, font: "DejaVu Sans")
#set raw(lang: none)
#show raw: set text(size: 7.6pt, font: "DejaVu Sans Mono")
#show table: set text(size: 6.6pt)
#let horizontalrule = align(center, line(length: 55%, stroke: 0.5pt + luma(65%)))
""" + s
io.open(p, "w", encoding="utf-8").write(s)
typst.compile(p, output="RESULT.pdf", root=".")
PY
echo "wrote RESULT.pdf"
