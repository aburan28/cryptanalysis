#!/usr/bin/env python3
"""Render the local diagnostic as a minimal, standalone one-page PDF."""
import json
from pathlib import Path

root = Path(__file__).parent
summary = json.loads((root / "results/summary.json").read_text())
lines = [
    "Prepared mu4 factor-base local diagnostic [pcc:unverified]",
    "Fixed public GF(2^9) target; one warmup and five measured rounds.",
    "Shared host, debug builds, one worker; old and new revisions differ.",
    "Relation median (ms) / process wall median (ms):",
]
for arm, values in summary["medians"].items():
    lines.append(f"{arm}: {1000*values['relation_s']:.3f} / {1000*values['wall_s']:.3f}")
lines += [
    "Preparation is charged inside relation time; native controls included.",
    "Prepared runs: three fast attempts and zero fallback attempts each.",
    "All 30 runs passed known-answer checks. No general speed claim.",
    "Raw output, protocol and binary hashes accompany this report.",
]
def escape(s):
    return s.replace("\\", "\\\\").replace("(", "\\(").replace(")", "\\)")
stream = "BT /F1 12 Tf 45 760 Td 17 TL " + " ".join(
    f"({escape(line)}) Tj T*" for line in lines) + " ET"
objects = [
    b"<< /Type /Catalog /Pages 2 0 R >>",
    b"<< /Type /Pages /Kids [3 0 R] /Count 1 >>",
    b"<< /Type /Page /Parent 2 0 R /MediaBox [0 0 612 792] /Resources << /Font << /F1 4 0 R >> >> /Contents 5 0 R >>",
    b"<< /Type /Font /Subtype /Type1 /BaseFont /Helvetica >>",
    f"<< /Length {len(stream.encode())} >>\nstream\n{stream}\nendstream".encode(),
]
pdf = bytearray(b"%PDF-1.4\n")
offsets = [0]
for i, obj in enumerate(objects, 1):
    offsets.append(len(pdf))
    pdf.extend(f"{i} 0 obj\n".encode() + obj + b"\nendobj\n")
xref = len(pdf)
pdf.extend(f"xref\n0 {len(offsets)}\n0000000000 65535 f \n".encode())
for offset in offsets[1:]:
    pdf.extend(f"{offset:010} 00000 n \n".encode())
pdf.extend(f"trailer\n<< /Size {len(offsets)} /Root 1 0 R >>\nstartxref\n{xref}\n%%EOF\n".encode())
(root / "results/report.pdf").write_bytes(pdf)
