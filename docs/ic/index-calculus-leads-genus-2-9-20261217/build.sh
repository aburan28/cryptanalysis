#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export SOURCE_DATE_EPOCH=1797465600
python3 lead-map.py
pandoc REPORT.md --from=gfm --lua-filter=pdf-figure.lua --pdf-engine=xelatex \
  -V geometry:margin=0.6in -V fontsize=10pt \
  -V mainfont='DejaVu Sans' -V monofont='DejaVu Sans Mono' -o REPORT.pdf
