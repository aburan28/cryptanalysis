#!/usr/bin/env python3
from pathlib import Path
import hashlib
import json
import subprocess
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parent
RAW = ROOT / "raw" / "frozen-p11"


def text(parts, x, y, value, size=24, color="#172033", weight=400, anchor="start"):
    parts.append(
        f'<text x="{x}" y="{y}" font-family="DejaVu Sans, sans-serif" font-size="{size}" '
        f'font-weight="{weight}" fill="{color}" text-anchor="{anchor}">{escape(str(value))}</text>'
    )


def panel(parts, x, y, w, h, title, subtitle=""):
    parts.append(
        f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="22" fill="#ffffff" '
        f'stroke="#d7deea" stroke-width="2"/>'
    )
    text(parts, x + 30, y + 46, title, 28, "#132238", 700)
    if subtitle:
        text(parts, x + 30, y + 76, subtitle, 18, "#637087")


def load():
    documents = []
    digests = []
    for i in (1, 2):
        raw = (RAW / f"run{i}.json").read_bytes()
        document = json.loads(raw)
        result_bytes = json.dumps(
            document["result"], sort_keys=True, separators=(",", ":")
        ).encode()
        digests.append(hashlib.sha256(result_bytes).hexdigest())
        replay = json.loads((RAW / f"run{i}.replay.json").read_text())["result"]
        assert replay["all_replayed"] and replay["targets_replayed"] == 16
        assert replay["global_relations_replayed"] == 16
        assert replay["modular_relations_replayed"] == 16
        documents.append(document)
    assert digests[0] == digests[1], "deterministic result payloads differ"
    result = documents[0]["result"]
    assert result["protocol"] == "EXP-QC-RANK1-37A-P11-20261223-V1"
    assert result["rank_certificate"] == "LMFDB:37.a1"
    assert result["certified_mordell_weil_rank"] == 1
    assert result["certified_rational_torsion_order"] == 1
    assert result["source_point_count"] == result["generator_order"] == 17
    assert result["generator_known_log"] == 1
    assert result["good_ordinary_reduction"]
    assert result["targets_evaluated"] == 16
    assert result["certified_global_lifts"] == 16
    assert result["certified_modular_relations"] == 16
    assert result["quadratic_chabauty_status"] == "blocked"
    assert result["quadratic_chabauty_candidates"] == 0
    assert result["quadratic_chabauty_recoveries"] == 0
    return documents[0], digests[0]


def main():
    document, result_digest = load()
    result = document["result"]
    source = document["receipt"]["source_commit"]
    binary = document["receipt"]["binary_blake3"]
    width, height = 1600, 1100
    s = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" viewBox="0 0 {width} {height}">',
        '<rect width="1600" height="1100" fill="#f5f7fb"/>',
        '<rect width="1600" height="14" fill="#147d92"/>',
    ]
    text(s, 70, 82, "Rank-one global lift before quadratic Chabauty", 42, "#132238", 700)
    text(s, 70, 124, "Exact rational relations, known-log reduction, coordinate custody, and an explicit QC blocker", 23)
    text(s, 1530, 45, "2026-12-22  |  [pcc:unverified]", 20, "#59677c", anchor="end")

    labels = ["target coordinates", "rank-one global lift", "exact global relation", "modular replay"]
    box_w, gap = 330, 45
    for i, label in enumerate(labels):
        x = 70 + i * (box_w + gap)
        s.append(
            f'<rect x="{x}" y="170" width="{box_w}" height="86" rx="16" fill="#e5f3ef" stroke="#62a88e" stroke-width="2"/>'
        )
        text(s, x + box_w / 2, 221, label, 20, "#185b45", 700, "middle")
        if i < len(labels) - 1:
            x1 = x + box_w + 8
            x2 = x + box_w + gap - 10
            s.append(
                f'<line x1="{x1}" y1="213" x2="{x2}" y2="213" stroke="#5f8f7f" stroke-width="3"/>'
            )
            s.append(
                f'<path d="M {x2 - 8} 205 L {x2 + 2} 213 L {x2 - 8} 221 Z" fill="#5f8f7f"/>'
            )

    panel(s, 70, 300, 1460, 205, "Construction achieved on the frozen synthetic panel", "LMFDB 37.a1: y^2 = x^3 - 16x + 16, P = (0,4); good ordinary reduction at p = 11")
    metrics = [
        ("1", "certified MW rank"),
        ("17", "prime source order"),
        ("16 / 16", "exact global lifts"),
        ("16 / 16", "modular relations"),
        ("2 / 2", "separate replays"),
    ]
    for i, (value, label) in enumerate(metrics):
        x = 105 + i * 286
        text(s, x, 408, value, 35, "#147d92", 700)
        text(s, x, 445, label, 18, "#5b687c")
    text(s, 100, 486, "Generator G = (0,4) has known logarithm 1; trace -5; every global and modular certificate replays.", 18, "#216e4e")

    panel(s, 70, 545, 710, 235, "What the construction costs", "Bounded generic global-multiple enumeration, n = 1,...,16 per target")
    text(s, 105, 665, f'{result["work"]["total_charged_ops"]:,}', 44, "#147d92", 700)
    text(s, 105, 704, "diagnostic operations", 20, "#5b687c")
    text(s, 105, 748, "The construction coefficient is an enumerated finite logarithm.", 19, "#8b493f")

    panel(s, 820, 545, 710, 235, "Coordinate custody and controls", "The constructor receives coordinates only; QC admission cannot read its coefficient")
    text(s, 855, 659, "PASS", 32, "#216e4e", 700)
    text(s, 855, 699, "double-and-add global replay", 19)
    text(s, 855, 731, "repeated-addition modular replay", 19)
    text(s, 855, 763, "wrong rank / mutation / off-curve rejection", 18, "#5b687c")

    panel(s, 70, 820, 1460, 185, "Quadratic Chabauty: blocked, with zero recoveries", "No generic height-pairing proposal or simplified formal sigma series is substituted")
    text(s, 105, 928, "Missing genuine global 11-adic heights with finite-place local terms", 23, "#8b493f", 700)
    text(s, 105, 966, "and normalized second-kind Coleman integrals with precision certificates.", 23, "#8b493f", 700)
    text(s, 105, 997, "A non-enumerative certified global target constructor also remains open.", 19, "#5b687c")

    text(s, 70, 1045, f"source {source[:12]}  |  binary BLAKE3 {binary[:16]}…  |  result SHA-256 {result_digest[:20]}…", 17, "#637087")
    text(s, 1530, 1078, "No ECDLP, general-target, QC-recovery, or performance claim", 18, "#8b493f", 700, "end")

    svg = "\n".join(s) + "\n</svg>\n"
    svg_path = ROOT / "REPORT.svg"
    svg_path.write_text(svg)
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(ROOT / "REPORT.pdf"), str(svg_path)], check=True)
    subprocess.run(["rsvg-convert", "-f", "png", "-o", str(ROOT / "REPORT.png"), str(svg_path)], check=True)
    print(f"result_sha256={result_digest}")
    print(f"source_commit={source}")
    print(f"binary_blake3={binary}")


if __name__ == "__main__":
    main()
