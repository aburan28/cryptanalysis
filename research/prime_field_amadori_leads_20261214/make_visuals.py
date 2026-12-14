#!/usr/bin/env python3
"""Deterministic explanatory diagram generator: LEAD_MAP.svg + LEAD_MAP.png.

Document-generation glue only. No curve arithmetic, research measurement, or
claim validation. PNG conversion uses rsvg-convert.
"""
from __future__ import annotations
import html
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent
W, H = 1400, 1040

HUB = {
    "x": 250, "y": 92, "w": 900, "h": 92, "fill": "#e0e7ff", "stroke": "#3730a3",
    "title": "Baseline: Amadori–Pintore–Sala (APS) one-relation random labeled factor base",
    "lines": [
        "R_i = [u_i]P + [v_i]Q with known labels; solve S_m(x_1,...,x_m)=0 over membership sets V_i;",
        "a signed zero sum gives A P + B Q = O and d = -A/B mod r (APS 2017/609, FFA 2018).",
        "Existing repo studies cover m=3 line/cubic divisor, Split4/Expanded4, label laws, replay and complete-cost protocol.",
    ],
    "title_size": 15, "body_size": 12,
}

LEADS_BOXES = [
    (40, 250, 650, 145, "#dbeafe", "#1d4ed8", "L2  Riemann–Roch divisor APS (priority 1)",
     ["f = A(x)+B(x)y in L(mO): norm N_f(X)=A(X)^2-B(X)^2 f_E(X), degree m, m-1 parameters.",
      "Require N_f | F_V: m=4 parabola divisor H=(aX^2+sX+t)^2-(X^3+aX+b), 3 vars; m=5 degree-5.",
      "Delta: general L(mO) divisor membership beyond m=3 line; recover APS m^m/m! partition loss.",
      "Prediction: exact m=4 root parity with Split4/Expanded4 on 3 cells; cost <=1.05x everywhere,",
      "first test: Rust m=4 divisor/remainder roots p~101,211,1009, 3 seeds, charged ledger."]),
    (40, 410, 650, 145, "#dbeafe", "#1d4ed8", "L4  APS m=4 split-S3 pair-root hash join (priority 2)",
     ["S4 = Res_Y(S3(x1,x2,Y), S3(x3,x4,Y)); hash quadratic Y-roots of S3 for V1xV2 and V3xV4.",
      "Pair tables ~ (s/4)^2 = Theta(p^{1/2}/16), expected exponent 0.5 (rho), no F4.",
      "Delta: executable non-F4 pair-root join with full charged ledger at 16/24-bit cells.",
      "Prediction: exact Split4/oracle roots; cold cost slope >=0.50 and not below matched rho.",
      "First test: Rust join over Fp/Fp2, p~2^16,2^20,2^24, Split4 + enumeration + rho controls."]),
    (40, 570, 650, 145, "#dbeafe", "#1d4ed8", "L3  Additive-closure labeled factor base (priority 3)",
     ["Close known-labeled points A under addition: F = A ∪ (A+A) ∪ ...; labels remain exact sums.",
      "Build exact alias row space of construction identities; quotient and count non-alias B!=0 rows.",
      "Delta: no atlas/APS test of additive closure with alias-rank quotient (existing labels only walk).",
      "Prediction: raw zero sums rise, non-alias informative yield within 0.95-1.05x random control (alias-only).",
      "First test: p~101,211,1009, m=3, exact triple join, alias rank over Zr, 30 random bases/size."]),
    (40, 730, 650, 145, "#dbeafe", "#1d4ed8", "L1  Anchored-target APS (priority 4)",
     ["Fix one summand to Q (or [k]P): solve S_m(X1..X_{m-1}, x(Q))=0 in m-1 partitions.",
      "Relation gives A P + (B+1) Q = O; recover d = -A/(B+1) when B+1 != 0.",
      "Delta: variable reduction not tested in APS; factor-base size rises s^{m-1}~p; m=3 is 2-var quadratic.",
      "Prediction: complete cost Omega(p^{1/2}) >= matched rho and worse than APS m=3 on toy cells.",
      "First test: extend native APS builder anchored m=3 on F101/F211/F1009 with exact ledger."]),
    (750, 250, 610, 175, "#ffedd5", "#c2410c", "L5  Deterministic affine-interval sumset coverage audit",
     ["Isolate ingredient (i) of Liu–Zhang–Ren ePrint 2026/3020: small affine-interval",
      "factor base with 2m-fold sumset covering E(F_p); Saroha 2026/3145 parameter fix.",
      "Delta: no atlas lead names this construction; lane8/9b only cite papers; independent of OpenAI theorem.",
      "Prediction: toy coverage holds, but practical 8-24-bit interval size exceeds contraction/rho budget.",
      "First test: read §§3-4 of both papers; Rust bitset/exact 2m-sumset checker r~2^12,2^16,2^20."]),
    (750, 455, 610, 185, "#fef3c7", "#b45309", "L6  Explicit-index Boolean tensor network for APS",
     ["Replace hashed factor-base membership in Bochum BTN encoding with m binary index variables",
      "selecting explicit labeled V_i entries (mux/table lookup) + Boolean addition circuit.",
      "Delta: new explicit-index representation regime under hashed-BTN lead reopen condition.",
      "Prediction: Omega(m s log s) edges > hashed encoding; no D.1 admission below astronomical b.",
      "First test: desk graph edge/degree count m=3,4 b=16,24,32 vs lane8 pins; stop early if not compact."]),
    (750, 670, 610, 175, "#ede9fe", "#6d28d9", "Cross-cutting prior-art boundary",
     ["Already covered in sibling crypto APS studies: E1-E5 label/encodings/covers, line divisor,",
      "trace reuse, unequal profiles, quartic Split4/Expanded4, replay/measurement, complete-cost protocol.",
      "Closed/exhausted atlas rows: low-degree algebraic membership, representation subset-sum, random",
      "coincidence harvest, isogeny transport, Xedni/surfaces, hashed BTN (except new representation L6).",
      "No canonical graph or leaderboard changes; no experiment run; all statements [pcc:unverified]."]),
]

HEADINGS = [
    (70, 232, "Amadori-esque deltas", "#1e3a8a"),
    (1010, 232, "Adjacent prime-field mechanisms", "#7c2d12"),
]
ARROWS = [
    (500, 184, 360, 250, "#1d4ed8"), (650, 184, 360, 410, "#1d4ed8"),
    (760, 184, 360, 570, "#1d4ed8"), (850, 184, 360, 730, "#1d4ed8"),
    (900, 184, 1050, 250, "#c2410c"), (960, 184, 1050, 455, "#b45309"),
    (980, 184, 1050, 670, "#6d28d9"),
]

def esc(s: str) -> str:
    return html.escape(s, quote=True)

def box(x, y, w, h, fill, stroke, title, lines, title_size=14, body_size=10.7):
    out = [
        f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="10" fill="{fill}" stroke="{stroke}" stroke-width="2"/>',
        f'<text x="{x+w/2}" y="{y+24}" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="{title_size}" font-weight="bold" fill="#111827">{esc(title)}</text>',
    ]
    for i, line in enumerate(lines):
        out.append(f'<text x="{x+12}" y="{y+45+i*16}" font-family="Helvetica,Arial,sans-serif" font-size="{body_size}" fill="#1f2937">{esc(line)}</text>')
    return out

def arrow(x1, y1, x2, y2, color="#334155", dash=False):
    d = ' stroke-dasharray="6,5"' if dash else ''
    return f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="2"{d} marker-end="url(#arrow)"/>'

def build_svg():
    parts = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<defs><marker id="arrow" markerWidth="8" markerHeight="8" refX="7" refY="4" orient="auto"><path d="M0,0 L8,4 L0,8 z" fill="#334155"/></marker></defs>',
        f'<rect width="{W}" height="{H}" fill="#f8fafc"/>',
        f'<text x="{W/2}" y="42" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="25" font-weight="bold" fill="#0f172a">New prime-field ECDLP leads: Amadori-esque and adjacent mechanisms (2026-12-14)</text>',
        f'<text x="{W/2}" y="68" text-anchor="middle" font-family="Helvetica,Arial,sans-serif" font-size="14" fill="#475569">Desk assessment only — no measurements, speedups or PCC claims; every box is an unverified proposal [pcc:unverified]. Prior-art atlas snapshot 7c4f0fd480.</text>',
    ]
    parts += box(HUB["x"],HUB["y"],HUB["w"],HUB["h"],HUB["fill"],HUB["stroke"],HUB["title"],HUB["lines"],HUB["title_size"],HUB["body_size"])
    for x,y,text,color in HEADINGS:
        parts.append(f'<text x="{x}" y="{y}" font-family="Helvetica,Arial,sans-serif" font-size="17" font-weight="bold" fill="{color}">{esc(text)}</text>')
    for tb in LEADS_BOXES:
        parts += box(*tb)
    for a in ARROWS:
        parts.append(arrow(*a))
    parts.append('</svg>')
    return '\n'.join(parts)

def main():
    (ROOT / 'LEAD_MAP.svg').write_text(build_svg())
    subprocess.run(['rsvg-convert', '-w', '1200', '-o', str(ROOT / 'LEAD_MAP.png'), str(ROOT / 'LEAD_MAP.svg')], check=True)

if __name__ == '__main__':
    main()
