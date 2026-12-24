#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
pandoc REPORT.md TABLES.md -t plain --wrap=none | iconv -f UTF-8 -t ASCII//TRANSLIT//IGNORE > report-body.txt
groff -Tps report-body.txt > report-body.ps
ps2pdf report-body.ps report-body.pdf
rsvg-convert -f pdf diagram.svg -o diagram.pdf
pdfunite report-body.pdf diagram.pdf report.pdf
rm report-body.txt report-body.ps report-body.pdf diagram.pdf
