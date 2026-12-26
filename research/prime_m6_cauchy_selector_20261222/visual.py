#!/usr/bin/env python3
"""Layout-only SVGs from already produced Rust result rows."""
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
rows = [json.loads(line) for line in (HERE / "rust_results.jsonl").read_text().splitlines()]
assert len(rows) == 4
blue, orange = "#2563eb", "#ea580c"
parts = ['<svg xmlns="http://www.w3.org/2000/svg" width="760" height="430" viewBox="0 0 760 430">',
         '<rect width="760" height="430" fill="white"/>',
         '<text x="45" y="36" font-size="21" font-family="Arial" font-weight="bold">Supported first pins among 256 natural targets</text>',
         '<text x="45" y="59" font-size="12" font-family="Arial" fill="#475569">Rust run 20261222T0937Z · full-point six-distinct positive-sign support · component only</text>',
         '<line x1="68" y1="350" x2="720" y2="350" stroke="#334155"/>']
for tick in [0, 5, 10, 15, 20, 25]:
    y = 350 - 10 * tick
    parts += [f'<line x1="64" y1="{y}" x2="720" y2="{y}" stroke="#e2e8f0"/>',
              f'<text x="54" y="{y+4}" text-anchor="end" font-size="12" font-family="Arial">{tick}</text>']
for i, row in enumerate(rows):
    x = 115 + i * 160
    for j, (key, color) in enumerate([("selected_hits", blue), ("control_hits", orange)]):
        value = row[key]
        y = 350 - value * 10
        parts += [f'<rect x="{x+j*44}" y="{y}" width="34" height="{value*10}" fill="{color}"/>',
                  f'<text x="{x+j*44+17}" y="{y-6}" text-anchor="middle" font-size="13" font-family="Arial">{value}</text>']
    parts += [f'<text x="{x+39}" y="373" text-anchor="middle" font-size="12" font-family="Arial">r={row["r"]:,}</text>',
              f'<text x="{x+39}" y="389" text-anchor="middle" font-size="11" font-family="Arial">N={row["n"]}</text>']
parts += [f'<rect x="125" y="402" width="13" height="13" fill="{blue}"/>',
          '<text x="143" y="414" font-size="12" font-family="Arial">Cauchy score</text>',
          f'<rect x="300" y="402" width="13" height="13" fill="{orange}"/>',
          '<text x="318" y="414" font-size="12" font-family="Arial">SHA control</text>',
          '</svg>']
(HERE / "score_hits.svg").write_text("\n".join(parts) + "\n")

flow = '''<svg xmlns="http://www.w3.org/2000/svg" width="760" height="190" viewBox="0 0 760 190">
<rect width="760" height="190" fill="white"/>
<text x="30" y="27" font-family="Arial" font-size="18" font-weight="bold">Tested relation path and cost boundary</text>
<g font-family="Arial" font-size="12" text-anchor="middle">
<rect x="25" y="61" width="128" height="65" rx="8" fill="#dbeafe" stroke="#2563eb"/><text x="89" y="85">Base + coordinate Q</text><text x="89" y="105">cold setup</text>
<rect x="190" y="61" width="128" height="65" rx="8" fill="#dbeafe" stroke="#2563eb"/><text x="254" y="85">Cauchy score</text><text x="254" y="105">choose one pin</text>
<rect x="355" y="61" width="160" height="65" rx="8" fill="#ffedd5" stroke="#ea580c"/><text x="435" y="85">Explicit 2+3 join</text><text x="435" y="105">all failed triples</text>
<rect x="552" y="61" width="178" height="65" rx="8" fill="#f1f5f9" stroke="#64748b"/><text x="641" y="85">Verified full-point row</text><text x="641" y="105">rank still untested</text>
</g><g stroke="#475569" stroke-width="2" fill="none"><path d="M153 94 H190"/><path d="M318 94 H355"/><path d="M515 94 H552"/></g>
<text x="30" y="158" font-family="Arial" font-size="12" fill="#334155">At N = c r^(1/6), c &lt; 720^(1/6): support probability ≤ C(N,6)/r &lt; 1; failed joins give Ω(N⁴)=Ω(r^(2/3)) for N rows.</text>
</svg>'''
(HERE / "mechanism.svg").write_text(flow + "\n")

invalid = '''<svg xmlns="http://www.w3.org/2000/svg" width="760" height="180" viewBox="0 0 760 180">
<rect width="760" height="180" fill="white"/>
<text x="25" y="26" font-family="Arial" font-size="18" font-weight="bold">Two invalid runs retained before the Rust measurement</text>
<g font-family="Arial" font-size="13" text-anchor="middle">
<rect x="28" y="57" width="205" height="71" rx="8" fill="#fee2e2" stroke="#dc2626"/><text x="130" y="81">09:26Z · source v0</text><text x="130" y="104">zero denominator; no rows</text>
<rect x="278" y="57" width="205" height="71" rx="8" fill="#fef3c7" stroke="#d97706"/><text x="380" y="81">09:27Z · corrected Python</text><text x="380" y="104">arithmetic language gate</text>
<rect x="528" y="57" width="205" height="71" rx="8" fill="#dcfce7" stroke="#16a34a"/><text x="630" y="81">09:37Z · committed Rust</text><text x="630" y="104">measured with Rust replay</text>
</g><g stroke="#64748b" stroke-width="2"><line x1="233" y1="92" x2="278" y2="92"/><line x1="483" y1="92" x2="528" y2="92"/></g>
<text x="27" y="155" font-family="Arial" font-size="12" fill="#334155">No Python arithmetic counts are used as result evidence.</text>
</svg>'''
(HERE / "invalid_flow.svg").write_text(invalid + "\n")
