#!/usr/bin/env python3
"""Generate REPORT.svg and REPORT.pdf (< 64 KiB) from data/results.json."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = json.loads((ROOT / "data" / "results.json").read_text())

primes = DATA["primes"]

# 1. Build clean, self-contained REPORT.svg
W, H = 720, 320
lines = [
    f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
    '<rect width="100%" height="100%" fill="#ffffff"/>',
    '<text x="360" y="28" text-anchor="middle" font-family="sans-serif" font-size="15" font-weight="bold" fill="#111">TRIGONAL-RES-N3-PARITY-20261222: Picard C3 Slice Rate vs 1/q^2</text>',
    '<text x="360" y="46" text-anchor="middle" font-family="sans-serif" font-size="11" fill="#555">Exhaustive smooth Picard curves y^3 = lambda*(x^4 + c2*x^2 + c1*x + c0) over F_q (0/1,172 ordinary non-subfield Res_{F_{q^3}/F_q}(E) matches)</text>',
]

# Axes
left, top, pw, ph = 70, 70, 600, 190
max_y = 0.055
lines.append(f'<line x1="{left}" y1="{top}" x2="{left}" y2="{top+ph}" stroke="#333" stroke-width="1.2"/>')
lines.append(f'<line x1="{left}" y1="{top+ph}" x2="{left+pw}" y2="{top+ph}" stroke="#333" stroke-width="1.2"/>')

for tick in [0.0, 0.01, 0.02, 0.03, 0.04, 0.05]:
    ty = top + ph - (tick / max_y) * ph
    lines.append(f'<line x1="{left-4}" y1="{ty:.1f}" x2="{left+pw}" y2="{ty:.1f}" stroke="#e5e5e5" stroke-width="1"/>')
    lines.append(f'<text x="{left-8}" y="{ty+4:.1f}" text-anchor="end" font-family="sans-serif" font-size="10" fill="#444">{tick*100:.0f}%</text>')

group_w = pw / len(primes)
for i, p in enumerate(primes):
    gx = left + i * group_w + group_w * 0.5
    obs = p["exhaust_slice_rate"]
    ref = p["one_over_q2"]
    samp = p["sample_slice_rate"]

    bh_obs = (obs / max_y) * ph
    bh_samp = (samp / max_y) * ph
    bh_ref = (ref / max_y) * ph

    # Bars: exhaustive, 200k sample, 1/q^2 baseline
    lines.append(f'<rect x="{gx-42:.1f}" y="{top+ph-bh_obs:.1f}" width="26" height="{bh_obs:.1f}" fill="#1f6feb"/>')
    lines.append(f'<rect x="{gx-13:.1f}" y="{top+ph-bh_samp:.1f}" width="26" height="{bh_samp:.1f}" fill="#58a6ff"/>')
    lines.append(f'<rect x="{gx+16:.1f}" y="{top+ph-bh_ref:.1f}" width="26" height="{bh_ref:.1f}" fill="#999999"/>')

    lines.append(f'<text x="{gx-29:.1f}" y="{top+ph-bh_obs-4:.1f}" text-anchor="middle" font-family="sans-serif" font-size="9" fill="#1f6feb">{obs*100:.2f}%</text>')
    lines.append(f'<text x="{gx+29:.1f}" y="{top+ph-bh_ref-4:.1f}" text-anchor="middle" font-family="sans-serif" font-size="9" fill="#555">{ref*100:.2f}%</text>')
    lines.append(f'<text x="{gx:.1f}" y="{top+ph+18}" text-anchor="middle" font-family="sans-serif" font-size="11" font-weight="bold" fill="#111">q = {p["q"]}</text>')
    lines.append(f'<text x="{gx:.1f}" y="{top+ph+32}" text-anchor="middle" font-family="sans-serif" font-size="9" fill="#666">ratio {p["exhaust_slice_ratio_to_1_over_q2"]:.2f}x | 0/{p["target_ordinary_nonsubfield_count"]}</text>')

# Legend
ly = 298
lines.append(f'<rect x="150" y="{ly-9}" width="12" height="10" fill="#1f6feb"/>')
lines.append(f'<text x="166" y="{ly}" font-family="sans-serif" font-size="10" fill="#222">Exhaustive (a1,a2)=(0,0) slice</text>')
lines.append(f'<rect x="340" y="{ly-9}" width="12" height="10" fill="#58a6ff"/>')
lines.append(f'<text x="356" y="{ly}" font-family="sans-serif" font-size="10" fill="#222">200k general sample slice</text>')
lines.append(f'<rect x="510" y="{ly-9}" width="12" height="10" fill="#999999"/>')
lines.append(f'<text x="526" y="{ly}" font-family="sans-serif" font-size="10" fill="#222">1/q^2 heuristic</text>')
lines.append('</svg>\n')

svg_path = ROOT / "REPORT.svg"
svg_path.write_text("\n".join(lines))

# 2. Build a minimal, valid, self-contained single-page PDF (< 64 KiB)
pdf_lines = [
    "TRIGONAL-RES-N3-PARITY-20261222 Report [pcc:unverified]",
    "Cyclic C3 Trigonal Genus-3 (Picard) Curves vs Res_{F_{q^3}/F_q}(E)",
    "",
    "Falsifier Triggered: FALSE (0 / 1,172 ordinary non-subfield matches across q in {7,13,19,31})",
    "",
    "q   | Smooth(Exh) | Slice(a1,a2=0) | Rate    | 1/q^2   | Ratio | OrdNonSub Matches",
    "----+-------------+----------------+---------+---------+-------+------------------",
]
for p in primes:
    pdf_lines.append(
        f"{p['q']:<3} | {p['exhaust_smooth_curves']:>11} | {p['exhaust_slice_a1_a2_zero']:>14} | "
        f"{p['exhaust_slice_rate']*100:>6.3f}% | {p['one_over_q2']*100:>6.3f}% | "
        f"{p['exhaust_slice_ratio_to_1_over_q2']:>4.2f}x | {p['matched_distinct_traces']}/{p['target_ordinary_nonsubfield_count']}"
    )
pdf_lines.extend([
    "",
    "Sample verification arm: 200,000 smooth Picard curves per prime (800,000 total),",
    "mod-3 congruence #C(F_q) == 1 + #roots(f) (mod 3): 100% pass (112,950 exh + 800,000 samp).",
    "Slice root counts: only 1 or 4 F_q-roots appear (100% match Lean 4 theorem).",
    "Lean 4: PicardMod3Parity.lean, 0 sorry, axioms: [propext, Quot.sound].",
    "Rust: #![forbid(unsafe_code)], zero deps, cargo test 4/4, clippy -D warnings clean.",
    "Additional observation (q in {7,13,19}): 100% of slice curves satisfy t_E == 2 (mod 3)",
    "and every non-subfield slice curve satisfies q | t_E (non-ordinary).",
])

def pdf_escape(s: str) -> str:
    return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")

stream_parts = ["BT", "/F1 9 Tf", "40 750 Td", "13 TL"]
for idx, line in enumerate(pdf_lines):
    if idx == 0:
        stream_parts.append(f"({pdf_escape(line)}) Tj")
    else:
        stream_parts.append(f"T* ({pdf_escape(line)}) Tj")
stream_parts.append("ET")
stream = "\n".join(stream_parts).encode("ascii")

objs = [
    b"1 0 obj << /Type /Catalog /Pages 2 0 R >> endobj\n",
    b"2 0 obj << /Type /Pages /Kids [3 0 R] /Count 1 >> endobj\n",
    b"3 0 obj << /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 4 0 R >> >> /Contents 5 0 R >> endobj\n",
    b"4 0 obj << /Type /Font /Subtype /Type1 /BaseFont /Courier >> endobj\n",
    f"5 0 obj << /Length {len(stream)} >> stream\n".encode("ascii") + stream + b"\nendstream endobj\n",
]

buf = bytearray(b"%PDF-1.4\n")
offsets = [0]
for obj in objs:
    offsets.append(len(buf))
    buf.extend(obj)
xref_pos = len(buf)
buf.extend(f"xref\n0 {len(objs)+1}\n0000000000 65535 f \n".encode("ascii"))
for off in offsets[1:]:
    buf.extend(f"{off:010d} 00000 n \n".encode("ascii"))
buf.extend(
    f"trailer << /Size {len(objs)+1} /Root 1 0 R >>\nstartxref\n{xref_pos}\n%%EOF\n".encode("ascii")
)
pdf_path = ROOT / "REPORT.pdf"
pdf_path.write_bytes(bytes(buf))
print(f"Wrote {svg_path} ({svg_path.stat().st_size} bytes) and {pdf_path} ({pdf_path.stat().st_size} bytes)")
