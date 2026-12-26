#!/usr/bin/env python3
"""Check the retained KT-032 toy control record and draw its result grid."""

import json
from pathlib import Path


root = Path(__file__).parent
raw = json.loads((root / "raw.json").read_text())
rows = raw["rows"]
assert len(rows) == 16
assert raw["source_commit"] == "98dd1580501913131eb8f604baaf6fc8d9b7fcb6"
assert raw["summary"]["original_registry_c5"] == "BLOCKED"
names = ["kummer", "dickson", "torus", "isogeny"]
for name in names:
    for suffix, code in [("at", 0), ("over", 3)]:
        pair = [r for r in rows if r["id"] == f"{name}_{suffix}"]
        assert len(pair) == 2 and {r["repeat"] for r in pair} == {1, 2}
        assert all(r["exit"] == code for r in pair)
        assert pair[0]["stdout"] == pair[1]["stdout"]
        assert pair[0]["stderr"] == pair[1]["stderr"]
        if code == 0:
            assert json.loads(pair[0]["stdout"])["tower_checked"] is True
            assert pair[0]["stderr"] == ""
        else:
            assert pair[0]["stdout"] == ""
            assert pair[0]["stderr"].startswith("pkm_tower_pilot: unsupported: ")
svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="700" height="270" viewBox="0 0 700 270">',
       '<rect width="700" height="270" fill="white"/>',
       '<text x="25" y="30" font-family="sans-serif" font-size="18">KT-032 amended toy pilot controls</text>',
       '<text x="25" y="51" font-family="sans-serif" font-size="12">Two identical local runs per case; original registry C5 remains blocked.</text>',
       '<text x="220" y="80" font-family="sans-serif" font-size="13">At ceiling: checked tower</text>',
       '<text x="455" y="80" font-family="sans-serif" font-size="13">Above ceiling: exit 3</text>']
for i, name in enumerate(names):
    y = 101 + i * 38
    svg += [f'<text x="25" y="{y+19}" font-family="sans-serif" font-size="14">{name}</text>',
            f'<rect x="220" y="{y}" width="205" height="27" rx="4" fill="#2b7d59"/>',
            f'<text x="230" y="{y+19}" font-family="sans-serif" font-size="12" fill="white">2/2 matching receipts</text>',
            f'<rect x="455" y="{y}" width="205" height="27" rx="4" fill="#2464a4"/>',
            f'<text x="465" y="{y+19}" font-family="sans-serif" font-size="12" fill="white">2/2 exact refusals</text>']
svg.append('</svg>')
(root / "result.svg").write_text("\n".join(svg) + "\n")
print("PASS: 16 retained rows, four matched pairs twice; original C5 BLOCKED")
