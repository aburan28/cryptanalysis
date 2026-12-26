#!/usr/bin/env bash
# Regenerate lanes.png and rsa_classical_leads_20261129.pdf from the Markdown
# and SVG in this directory. Both outputs exceed the 64 KiB artifact-store
# threshold (docs/artifacts.md) and are not committed; push them with
#   python3 tools/artifacts/artifacts.py push research/rsa_classical_leads_20261129/
# Requires pandoc and the Playwright Chromium (require('playwright') must resolve).
set -euo pipefail
cd "$(dirname "$0")"
DIR="$PWD"
TMP="$(mktemp -d)"
pandoc -s --metadata title="RSA classical cryptanalysis leads 2–4 (preregistered 2026-11-29)" \
  README.md LEAD-2-FACTEXP-exponent-claim-screen.md LEAD-3-COPRSA-coppersmith-at-scale.md \
  LEAD-4-RSAORC-oracle-harness.md REPORT.md RED_TEAM.md -o "$TMP/leads.html"
cat > "$TMP/render.js" <<JS
const { chromium } = require('playwright');
(async () => {
  const b = await chromium.launch();
  const p = await b.newPage();
  await p.goto('file://$TMP/leads.html');
  await p.addStyleTag({content:'body{max-width:800px;margin:auto;font-family:Helvetica,Arial,sans-serif;font-size:11pt} table{border-collapse:collapse} td,th{border:1px solid #999;padding:3px 6px;vertical-align:top}'});
  await p.pdf({path:'$DIR/rsa_classical_leads_20261129.pdf', format:'A4', margin:{top:'18mm',bottom:'18mm',left:'16mm',right:'16mm'}, printBackground:true});
  await p.setViewportSize({width:900,height:420});
  await p.goto('file://$DIR/lanes.svg');
  await p.screenshot({path:'$DIR/lanes.png'});
  await b.close();
})().catch(e => { console.error(e); process.exit(1); });
JS
node "$TMP/render.js"
rm -rf "$TMP"
ls -la "$DIR"/lanes.png "$DIR"/rsa_classical_leads_20261129.pdf
