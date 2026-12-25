#!/usr/bin/env python3
"""Build REPORT.pdf for research/djpt2611-leads-20261209 from README.md.

Converts the README's markdown subset (headings, lists, bold, code spans,
pipe tables) to Typst markup, embeds mapping.svg, and compiles with the typst
binary. No pandoc/pdflatex/typst is installed system-wide on this host, so the
binary is fetched from the typst GitHub release when absent (see session log).
Deterministic: same README.md + typst version -> same PDF.

Usage: python3 make_report_pdf.py [typst-binary]
"""
import pathlib
import re
import shutil
import subprocess
import sys

HERE = pathlib.Path(__file__).resolve().parent
SRC = HERE / "README.md"
TYP = HERE / "REPORT.typ"
PDF = HERE / "REPORT.pdf"
IMG = "mapping.svg"

ESCAPE_CHARS = ["#", "$", "*", "_", "[", "]", "<", ">", "@"]


def inline(s: str) -> str:
    """Escape typst-special chars outside code spans, then un-double bold."""
    parts = re.split(r"(`[^`]*`)", s)
    out = []
    for p in parts:
        if len(p) >= 2 and p.startswith("`") and p.endswith("`"):
            out.append(p)
            continue
        q = p
        for ch in ESCAPE_CHARS:
            q = q.replace(ch, "\\" + ch)
        q = re.sub(r"\\\*\\\*(.+?)\\\*\\\*", r"*\1*", q)
        out.append(q)
    return "".join(out)


def convert_table(block: list[str]) -> str:
    rows = []
    for line in block:
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        if all(re.fullmatch(r":?-{2,}:?", c) for c in cells):
            continue  # separator row
        rows.append(cells)
    ncol = max(len(r) for r in rows)
    lines = ["#table(", "  columns: (" + ", ".join(["auto"] * ncol) + "),",
             "  align: left,", "  stroke: 0.4pt + rgb(\"#9ca3af\"),",
             "  inset: 5pt,"]
    for i, r in enumerate(rows):
        cells = [inline(c) for c in r]
        if i == 0:
            cells = ["*" + c + "*" for c in cells]
        while len(cells) < ncol:
            cells.append("")
        cells = ["[" + c + "]" for c in cells]
        lines.append("  " + ", ".join(cells) + ",")
    lines.append(")")
    return "\n".join(lines)


def convert(md: str) -> str:
    out = []
    lines = md.split("\n")
    i = 0
    while i < len(lines):
        line = lines[i]
        if line.startswith("|"):
            block = []
            while i < len(lines) and lines[i].startswith("|"):
                block.append(lines[i])
                i += 1
            out.append(convert_table(block))
            continue
        m = re.match(r"^(#{1,6})\s+(.*)$", line)
        if m:
            out.append("=" * len(m.group(1)) + " " + inline(m.group(2)))
            i += 1
            continue
        m = re.match(r"^(\s*)([-]|\d+\.)\s+(.*)$", line)
        if m:
            indent, marker, rest = m.groups()
            out.append(indent + marker + " " + inline(rest))
            i += 1
            continue
        out.append(inline(line))
        i += 1
    return "\n".join(out)


def main() -> int:
    typst = sys.argv[1] if len(sys.argv) > 1 else shutil.which("typst")
    if not typst:
        print("typst binary not found; pass it as argv[1]", file=sys.stderr)
        return 2
    body = convert(SRC.read_text())
    header = (
        '#set page(paper: "a4", margin: 1.9cm)\n'
        "#set text(size: 9.3pt, lang: \"en\")\n"
        "#set par(leading: 0.62em)\n"
        "#show heading: it => block(above: 0.9em, below: 0.5em, it)\n\n"
    )
    figure = (
        "\n\n#pagebreak()\n= Mapping diagram\n\n"
        f"#image(\"{IMG}\", width: 100%)\n"
    )
    TYP.write_text(header + body + figure)
    r = subprocess.run([typst, "compile", str(TYP), str(PDF), "--root", str(HERE)],
                       capture_output=True, text=True)
    if r.stdout.strip():
        print(r.stdout.strip())
    if r.stderr.strip():
        print(r.stderr.strip(), file=sys.stderr)
    if r.returncode != 0:
        return r.returncode
    print(f"wrote {PDF.name} ({PDF.stat().st_size} bytes), {TYP.stat().st_size} bytes typst source")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
