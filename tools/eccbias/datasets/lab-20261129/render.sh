#!/usr/bin/env bash
# Render REPORT.md (with the SVG figures) to REPORT.pdf with pandoc and headless Chromium.
# The PDF is not committed (repository policy keeps PDFs over 64 KiB out of Git); regenerate it here.
set -euo pipefail
cd "$(dirname "$0")"
pandoc REPORT.md -s --metadata pagetitle="eccbias demonstration run" -o /tmp/eccbias-report.html
cat >> /tmp/eccbias-report.html <<'EOF'
<h2>Figures</h2>
<h3>scalar_v1 dendrogram</h3><img src="groups/dendrogram.scalar_v1.svg" style="width:100%">
<h3>nonce_v1 dendrogram</h3><img src="groups/dendrogram.nonce_v1.svg" style="width:100%">
<h3>encoding_v1 dendrogram</h3><img src="groups/dendrogram.encoding_v1.svg" style="width:100%">
<h3>scalar_v1 msb5 marginals</h3><img src="groups/marginal.scalar_v1.msb5.svg" style="width:100%">
<h3>scalar_v1 clamped marginals</h3><img src="groups/marginal.scalar_v1.clamped.svg" style="width:100%">
<h3>nonce_v1 low_s marginals</h3><img src="groups/marginal.nonce_v1.low_s.svg" style="width:100%">
EOF
cp /tmp/eccbias-report.html ./_report.html
node -e "
const { chromium } = require('playwright');
(async () => { const b = await chromium.launch(); const p = await b.newPage();
await p.goto('file://' + process.cwd() + '/_report.html'); await p.waitForTimeout(1000);
await p.pdf({path: 'REPORT.pdf', format: 'A4', printBackground: true, margin: {top:'15mm',bottom:'15mm',left:'12mm',right:'12mm'}});
await b.close(); })();"
rm -f _report.html
ls -la REPORT.pdf
