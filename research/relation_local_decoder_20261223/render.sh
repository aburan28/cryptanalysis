#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
pandoc REPORT.md TABLES.md --pdf-engine=lualatex -V geometry:margin=0.65in -V fontsize=10pt -o report-body.pdf
rsvg-convert -f pdf diagram.svg -o diagram.pdf
pdfunite report-body.pdf diagram.pdf report.pdf
rm report-body.pdf diagram.pdf
