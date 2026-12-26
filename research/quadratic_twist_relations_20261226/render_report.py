#!/usr/bin/env python3
"""Build deterministic text SVG and ASCII-only vector PDF report."""
from pathlib import Path
from xml.sax.saxutils import escape
import json
import textwrap

ROOT = Path(__file__).resolve().parent


def make_svg():
    boxes = [
        (260, 120, 480, 90, "#e8f1fa", ["Mixed decomposition", "R = S_E + S_T  (R ordinary)"]),
        (70, 300, 350, 110, "#e6f4ea", ["Trace 1 + pi", "2R = 2 S_E", "odd order: R = S_E"]),
        (580, 300, 350, 110, "#fff3e0", ["Anti-trace 1 - pi", "0 = 2 S_T", "odd order: S_T = O"]),
        (70, 500, 350, 95, "#f3e8fd", ["Shorter ordinary row", "already in direct S2/S3 search"]),
        (580, 500, 350, 95, "#fce8e6", ["Independent zero-sum twist relation", "no ordinary logarithmic information"]),
        (150, 680, 700, 90, "#eceff1", ["Exact row-set equality; equal rank and coverage", "raw mixed/unique = 129.6 and 207; evaluation ratios = 6.30x and 8.44x"]),
    ]
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="850" viewBox="0 0 1000 850">',
           '<rect width="1000" height="850" fill="white"/>',
           '<style>text{font-family:Arial,Helvetica,sans-serif;fill:#17202a;text-anchor:middle}.title{font-size:28px;font-weight:bold;fill:#12304a}.box{stroke:#263238;stroke-width:2}.arrow{stroke:#455a64;stroke-width:2;fill:none;marker-end:url(#a)}</style>',
           '<defs><marker id="a" markerWidth="10" markerHeight="10" refX="8" refY="3" orient="auto"><path d="M0,0 L0,6 L9,3 z" fill="#455a64"/></marker></defs>',
           '<text class="title" x="500" y="65">Mixed twist relations split under Frobenius</text>']
    for x, y, w, h, color, lines in boxes:
        out.append(f'<rect class="box" x="{x}" y="{y}" width="{w}" height="{h}" rx="14" fill="{color}"/>')
        for i, line in enumerate(lines):
            out.append(f'<text x="{x+w/2}" y="{y+32+i*25}" font-size="18">{escape(line)}</text>')
    out += ['<path class="arrow" d="M400 210 L260 300"/>', '<path class="arrow" d="M600 210 L740 300"/>',
            '<path class="arrow" d="M245 410 L245 500"/>', '<path class="arrow" d="M755 410 L755 500"/>',
            '</svg>']
    (ROOT / "projection.svg").write_text("\n".join(out) + "\n", encoding="ascii")


def pdf_escape(s):
    return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")


class Canvas:
    def __init__(self): self.ops = []
    def text(self, x, y, s, size=10, font="F1"):
        s = s.encode("ascii", "replace").decode("ascii")
        self.ops.append(f"0.09 0.10 0.12 rg BT /{font} {size} Tf 1 0 0 1 {x} {y} Tm ({pdf_escape(s)}) Tj ET")
    def rect(self, x, y, w, h, fill=None):
        if fill: self.ops.append(f"{fill} rg {x} {y} {w} {h} re f 0.1 0.1 0.1 RG {x} {y} {w} {h} re S")
        else: self.ops.append(f"{x} {y} {w} {h} re S")
    def line(self, x1, y1, x2, y2): self.ops.append(f"{x1} {y1} m {x2} {y2} l S")
    def stream(self): return ("\n".join(self.ops) + "\n").encode("ascii")


def paragraph(c, x, y, text, width=95, size=9, leading=13, font="F1"):
    for line in textwrap.wrap(text, width=width):
        c.text(x, y, line, size, font); y -= leading
    return y - 5


def build_pdf():
    data = json.loads((ROOT / "results.json").read_text())
    small, large = [r["metrics"] for r in data]
    pages = []

    c = Canvas()
    c.text(80, 742, "Quadratic twists as an auxiliary relation source", 20, "F2")
    c.text(150, 716, "Formal-resultant Rust replay | 26 December 2026", 12, "F1")
    c.text(65, 690, "Producer-run controls; no independent PCC standing or ECDLP speedup claim. [pcc:unverified]", 8)
    c.rect(205, 580, 200, 62, "0.91 0.95 0.98")
    c.text(235, 620, "Mixed decomposition", 11, "F2"); c.text(225, 598, "R = S_E + S_T (R ordinary)", 10)
    c.rect(55, 430, 220, 78, "0.90 0.96 0.92"); c.rect(337, 430, 220, 78, "1.0 0.95 0.88")
    c.text(105, 482, "Trace 1 + pi", 11, "F2"); c.text(105, 461, "2R = 2 S_E", 10); c.text(90, 441, "odd order: R = S_E", 10)
    c.text(380, 482, "Anti-trace 1 - pi", 11, "F2"); c.text(395, 461, "0 = 2 S_T", 10); c.text(375, 441, "odd order: S_T = O", 10)
    c.line(260, 580, 175, 508); c.line(350, 580, 440, 508)
    c.rect(55, 315, 220, 70, "0.95 0.91 0.99"); c.rect(337, 315, 220, 70, "0.99 0.91 0.90")
    c.text(85, 355, "Shorter ordinary row", 10, "F2"); c.text(70, 334, "already in direct S2/S3 search", 9)
    c.text(355, 355, "Independent zero-sum twist relation", 9, "F2"); c.text(370, 334, "no ordinary log information", 9)
    c.line(165, 430, 165, 385); c.line(447, 430, 447, 385)
    c.rect(80, 220, 452, 58, "0.93 0.94 0.95")
    c.text(115, 255, "Exact row-set equality, equal rank and coverage", 10, "F2")
    c.text(95, 234, "raw mixed/unique = 129.6 and 207; evaluation ratios = 6.30x and 8.44x", 9)
    c.text(55, 175, "Conclusion", 14, "F2")
    paragraph(c, 55, 150, "Every mixed relation splits into a shorter ordinary relation and an independent zero-sum twist relation. The deduplicated mixed rows equal the direct lower-arity rows exactly; no additional ordinary rank or coverage is observed. [pcc:unverified]", 100, 10, 14)
    pages.append(c)

    c = Canvas(); c.text(55, 742, "Mixed versus direct lower-arity rows", 15, "F2")
    rows = [
        ["Box", "Mixed raw", "Direct raw", "Mixed unique", "Direct unique", "Rank", "Coverage"],
        ["0..7", f"{small['mixed_decompositions']:,}", f"{small['direct_decompositions']:,}", str(small['mixed_unique_target_rows']), str(small['direct_unique_target_rows']), str(small['mixed_rank']), f"{small['mixed_coverage']}/96"],
        ["0..11", f"{large['mixed_decompositions']:,}", f"{large['direct_decompositions']:,}", str(large['mixed_unique_target_rows']), str(large['direct_unique_target_rows']), str(large['mixed_rank']), f"{large['mixed_coverage']}/96"],
        [],
        ["Box", "Ordinary S5", "Ordinary+mixed", "Ordinary+direct", "Union rank", "Union coverage", ""],
        ["0..7", "492", "492", "492", "5", "94/96", ""],
        ["0..11", "1,742", "1,756", "1,756", "7", "96/96", ""],
        [],
        ["Box", "Augmented S5", "Ordinary S5", "Direct", "Baseline", "Ratio", ""],
        ["0..7", "196,608", "30,000", "1,200", "31,200", "6.301538x", ""],
        ["0..11", "995,328", "115,248", "2,688", "117,936", "8.439560x", ""],
    ]
    y = 705
    for row in rows:
        if not row: y -= 25; continue
        x = 45
        for i, value in enumerate(row):
            c.text(x, y, value, 8.5, "F2" if y == 705 or row[0] == "Box" else "F1")
            x += [52, 92, 90, 92, 92, 68, 68][i]
        y -= 24
    paragraph(c, 55, 430, "Target-row set differences are empty in both directions. Raw mixed decompositions per unique row are 129.6 and 207, versus 3.6 and 3.375 for direct search. [pcc:unverified]", 105, 10, 15)
    paragraph(c, 55, 370, "The complete ordinary-plus-mixed and ordinary-plus-direct unions are exactly equal. Evaluation figures are exact counts, not wall times or an end-to-end DLP comparison. [pcc:unverified]", 105, 10, 15)
    pages.append(c)

    c = Canvas(); c.text(55, 742, "Degeneracies, correction, and validation", 15, "F2")
    c.text(60, 705, "Box       Repeated twist pair       Nonrepeating three twist       One-summand rows", 9, "F2")
    c.text(60, 680, "0..7           6,480                           0                           0", 9)
    c.text(60, 655, "0..11         21,840                       1,344                          14", 9)
    y = paragraph(c, 55, 610, "Formal Semaev specialization retains generic resultant degrees. Corrected raw values are: small S5 roots 4,364 (+12); large S5 roots 17,994 (+81); large mixed decompositions 23,184 (+336); large nonrepeating three-twist cases 1,344 (+336). Unique rows, rank, coverage, evaluation ratios, and the negative interpretation are unchanged. [pcc:unverified]", 105, 10, 15)
    c.text(55, y, "Validation", 13, "F2"); y -= 25
    y = paragraph(c, 55, y, "Standalone Rust 1.101.0, standard library only. Release and test compilation pass with -D warnings. Seven tests pass, including formal S4/S5 controls, 150 resultant comparisons, actual S3 roots, and both exhaustive expected-count replays. Every accepted mixed relation is checked by explicit extension-field arithmetic. [pcc:unverified]", 105, 10, 15)
    c.text(55, y, "Scope", 13, "F2"); y -= 25
    y = paragraph(c, 55, y, "One public toy curve, two boxes, and four-summand S5. This is not a large-curve benchmark, matched-rho timing study, or proof that every possible twist construction fails. [pcc:unverified]", 105, 10, 15)
    c.text(55, y, "Sources", 13, "F2"); y -= 25
    paragraph(c, 55, y, "Joux-Vitse: https://hal.science/hal-01981543/document; Semaev: https://arxiv.org/abs/1504.01175; SafeCurves: https://safecurves.cr.yp.to/twist.html. Reproduction: suite/examples/quadratic_twist_relations.rs; metrics: results.json; hashes: SHA256SUMS.", 110, 8.5, 12)
    pages.append(c)

    objects = [None]
    def add(data): objects.append(data); return len(objects) - 1
    regular = add(b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>")
    bold = add(b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica-Bold >>")
    pages_id = add(None); catalog_id = add(None)
    page_ids = []
    for canvas in pages:
        stream = canvas.stream()
        content_id = add(b"<< /Length " + str(len(stream)).encode() + b" >>\nstream\n" + stream + b"endstream")
        page_id = add(f"<< /Type /Page /Parent {pages_id} 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 {regular} 0 R /F2 {bold} 0 R >> >> /Contents {content_id} 0 R >>".encode())
        page_ids.append(page_id)
    objects[pages_id] = f"<< /Type /Pages /Kids [{' '.join(f'{i} 0 R' for i in page_ids)}] /Count {len(page_ids)} >>".encode()
    objects[catalog_id] = f"<< /Type /Catalog /Pages {pages_id} 0 R >>".encode()
    out = bytearray(b"%PDF-1.4\n"); offsets = [0]
    for i in range(1, len(objects)):
        offsets.append(len(out)); out += f"{i} 0 obj\n".encode() + objects[i] + b"\nendobj\n"
    xref = len(out); out += f"xref\n0 {len(objects)}\n".encode() + b"0000000000 65535 f \n"
    for offset in offsets[1:]: out += f"{offset:010d} 00000 n \n".encode()
    out += f"trailer\n<< /Size {len(objects)} /Root {catalog_id} 0 R >>\nstartxref\n{xref}\n%%EOF\n".encode()
    assert all(byte < 128 for byte in out)
    (ROOT / "quadratic_twist_relations_20261226.pdf").write_bytes(out)


if __name__ == "__main__":
    make_svg(); build_pdf()
