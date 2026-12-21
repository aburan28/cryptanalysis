#!/usr/bin/env python3
from pathlib import Path
import hashlib
import json
import subprocess
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parent
EXPECTED = {
    "e2e-p67": "00bd50488dbd10df25239cf53e9f8635cb87e148727d108d3e2a1f2462130016",
    "hilbert": "c6694c40e6fa4c690e3cbaa73540cb18d2862f97172c876bbb0ccfdc8eaf9cfe",
    "hilbert-n12": "2b92124eac00d4e9c7f3d71ae9c2b7c3929c4912febff2843aed74dad5768d1f",
    "tensor-e2e-p5": "fcae09192ddccdb71851f1d109ebd72532c6d2384ff044f110eeae1fa5f14270",
    "tensor-e2e-p67": "276f6ceaddc4158b87674e3bc1bc1f55dfbcb7f542e212f74ee9e3bc4713f634",
    "lie-coleman-p67": "7b09cf704a9c05d20e260d23c36e63e805d6423595ba02255c71c9d9d0b4646e",
}


def load_pair(name):
    raw = [(ROOT / "raw" / name / f"run{i}.json").read_bytes() for i in (1, 2)]
    assert raw[0] == raw[1], f"{name}: reports differ"
    assert hashlib.sha256(raw[0]).hexdigest() == EXPECTED[name], f"{name}: wrong hash"
    return json.loads(raw[0])["result"]


def load_tensor_pair(name):
    raw = [(ROOT / "raw" / name / f"run{i}.json").read_bytes() for i in (1, 2)]
    assert raw[0] == raw[1], f"{name}: reports differ"
    assert hashlib.sha256(raw[0]).hexdigest() == EXPECTED[name], f"{name}: wrong hash"
    receipt = json.loads(raw[0])
    assert receipt["schema"] == "hashed-ecdl-coordinate-receipt/v1"
    assert receipt["problem"]["target"] is None
    report = receipt["report"]
    for i in (1, 2):
        replay = (ROOT / "raw" / name / f"run{i}.verify.log").read_text()
        assert f"verified: {report['expected_targets']} targets" in replay
    return report


def text(parts, x, y, value, size=24, color="#172033", weight=400, anchor="start"):
    parts.append(
        f'<text x="{x}" y="{y}" font-family="DejaVu Sans, sans-serif" font-size="{size}" '
        f'font-weight="{weight}" fill="{color}" text-anchor="{anchor}">{escape(str(value))}</text>'
    )


def line(parts, x1, y1, x2, y2, color="#a9b4c5", width=2, dash=""):
    extra = f' stroke-dasharray="{dash}"' if dash else ""
    parts.append(
        f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" '
        f'stroke-width="{width}"{extra}/>'
    )


def panel(parts, x, y, w, h, title, subtitle=""):
    parts.append(
        f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="22" fill="#ffffff" '
        f'stroke="#d7deea" stroke-width="2"/>'
    )
    text(parts, x + 30, y + 48, title, 28, "#132238", 700)
    if subtitle:
        text(parts, x + 30, y + 78, subtitle, 18, "#637087")


def chart(parts, x, y, w, h, result, label):
    degrees = result["cells"][0]["degrees"]
    assert all(cell["degrees"] == degrees for cell in result["cells"])
    left, top = x + 72, y + 145
    cw, ch = w - 110, h - 260
    ymax = max(row["columns"] for row in degrees)
    for tick in range(6):
        value = round(ymax * tick / 5)
        yy = top + ch - ch * tick / 5
        line(parts, left, yy, left + cw, yy, "#e7ebf2", 1)
        text(parts, left - 14, yy + 6, value, 15, "#6c778a", anchor="end")
    line(parts, left, top, left, top + ch, "#8996a9")
    line(parts, left, top + ch, left + cw, top + ch, "#8996a9")
    series = [("columns", "#a7b2c3", "monomial columns", "8 8"),
              ("control_rank", "#e69f00", "matched control", ""),
              ("box_rank", "#147d92", "factor-base box", "")]
    for key, color, _, dash in series:
        points = []
        for row in degrees:
            xx = left + (row["degree"] - 1) * cw / (len(degrees) - 1)
            yy = top + ch - row[key] * ch / ymax
            points.append((xx, yy))
        coords = " ".join(f"{xx:.2f},{yy:.2f}" for xx, yy in points)
        parts.append(
            f'<polyline points="{coords}" fill="none" stroke="{color}" stroke-width="4" '
            f'stroke-linecap="round" stroke-linejoin="round" stroke-dasharray="{dash}"/>'
        )
        for xx, yy in points:
            parts.append(f'<circle cx="{xx:.2f}" cy="{yy:.2f}" r="4" fill="{color}"/>')
    for row in degrees:
        xx = left + (row["degree"] - 1) * cw / (len(degrees) - 1)
        text(parts, xx, top + ch + 30, row["degree"], 15, "#6c778a", anchor="middle")
    text(parts, left + cw / 2, top + ch + 54, "total degree", 17, "#58657a", anchor="middle")
    for i, (_, color, name, _) in enumerate(series):
        lx = left + i * (cw / 3)
        line(parts, lx, y + h - 30, lx + 28, y + h - 30, color, 4)
        text(parts, lx + 38, y + h - 24, name, 15, "#4f5d73")
    last = degrees[-1]
    text(parts, x + 30, y + 112,
         f'{label}: 9/9 controls | 0 below-N signals | degree-N box/control {last["box_rank"]}/{last["control_rank"]}',
         16, "#216e4e", 700)


def solver_counters(path):
    result = {}
    for line in Path(path).read_text(errors="replace").splitlines():
        words = line.split()
        if len(words) >= 3 and words[0] == "c" and words[1] in {
            "decisions:", "conflicts:", "propagations:", "restarts:"
        }:
            result[words[1][:-1]] = int(words[2])
    assert {"decisions", "conflicts", "propagations", "restarts"} <= result.keys()
    return result


def tensor_panel(parts, x, y, w, result, title, subtitle):
    panel(parts, x, y, w, 240, title, subtitle)
    text(parts, x + 30, y + 122,
         f'{result["verified_recoveries"]} / {result["expected_targets"]} verified targets',
         29, "#216e4e", 700)
    metrics = [(result["total_relations"], "relations"),
               (result["total_charged_steps"], "solver steps"),
               (result["total_replay_steps"], "replay steps")]
    for i, (value, label) in enumerate(metrics):
        xx = x + 30 + i * (w - 60) / 3
        text(parts, xx, y + 170, f"{value:,}", 24, "#147d92", 700)
        text(parts, xx, y + 195, label, 16, "#637087")
    text(parts, x + 30, y + 226,
         f'Functional: {len(result["rows"])} rows | recursive calls: {result["total_recursive_calls"]} | errors: {result["error_calls"] + result["verification_failures"]}',
         16, "#6a5b43")


def main():
    e2e = load_pair("e2e-p67")
    n8 = load_pair("hilbert")
    n12 = load_pair("hilbert-n12")
    tensor5 = load_tensor_pair("tensor-e2e-p5")
    tensor67 = load_tensor_pair("tensor-e2e-p67")
    lie = load_pair("lie-coleman-p67")
    assert e2e["all_verified"] and e2e["work_complete"]
    assert e2e["targets_evaluated"] == e2e["verified_recoveries"] == 52
    for result, size, rows in ((n8, 8, 240), (n12, 12, 552)):
        assert result["base_size"] == size
        assert result["all_positive_controls_pass"] and result["signal_count"] == 0
        assert len(result["cells"]) == 9
        assert all(cell["relation_rows"] == cell["control_rows"] == rows for cell in result["cells"])
    for result, count in ((tensor5, 6), (tensor67, 52)):
        assert result["expected_targets"] == result["targets_evaluated"] == count
        assert result["verified_recoveries"] == count
        assert result["error_calls"] == result["verification_failures"] == 0
        assert result["all_verified"] and result["work_complete"]
        assert result["backends"] == ["Functional"] and result["total_recursive_calls"] == 0
        assert [row["expected_scalar"] for row in result["rows"]] == [str(i) for i in range(1, count + 1)]
        targets = {json.dumps(row["target"], sort_keys=True) for row in result["rows"]}
        assert len(targets) == count
    static = ROOT / "raw/static-two-chord-s5"
    baseline1 = solver_counters(static / "run1/planted.full-theory.solver.log")
    baseline2 = solver_counters(static / "run2/planted.full-theory.solver.log")
    assert baseline1 == baseline2 == {"decisions": 403, "conflicts": 1070, "propagations": 781, "restarts": 167}
    replay = json.loads((static / "run1/planted.full-theory.replay.json").read_text())
    assert replay["group_replay"] and replay["selector_assignment_hex"] == "2eddf"
    assert "VERIFIED" in (static / "run1/planted.full-theory.unique.drat-check.log").read_text()
    compact1 = solver_counters(static / "run1/planted.two-chord.solver.log")
    compact2 = solver_counters(static / "run2/planted.two-chord.solver.log")
    assert compact1["decisions"] == 8215419 and compact2["decisions"] == 8160310
    kissat_solution = (ROOT / "raw/static-two-chord-kissat/planted.solution").read_text()
    assert "s UNKNOWN" in kissat_solution
    kissat = solver_counters(ROOT / "raw/static-two-chord-kissat/planted.solution")
    assert kissat["decisions"] == 5475994
    functional_solution = (ROOT / "raw/functional-two-chord-s5/run1/planted.solution").read_text()
    assert "UNKNOWN" in functional_solution
    functional = solver_counters(ROOT / "raw/functional-two-chord-s5/run1/planted.solver.log")
    assert functional["decisions"] == 5145163
    assert functional["conflicts"] == 1771407
    assert functional["propagations"] == 1909254003
    assert lie["targets_evaluated"] == 52 and lie["error_calls"] == 0
    assert lie["all_formal_controls_pass"] and lie["all_gauge_checks_pass"]
    assert lie["linear_verified"] == 4 and lie["quadratic_verified"] == 6
    assert lie["gauge_wrong_fits_total"] == lie["gauge_expected_wrong_total"] == 2652

    width, height = 1600, 3800
    s = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">',
        '<rect width="1600" height="3800" fill="#f5f7fb"/>',
        '<rect width="1600" height="14" fill="#147d92"/>',
    ]
    text(s, 70, 85, "Prime-field lifting: E2E control and relation search", 42, "#132238", 700)
    text(s, 70, 128, "Exact certificates on a finite control; two bounded nulls for extra low-degree structure", 23)
    text(s, 1530, 45, "2026-12-20  |  [pcc:unverified]", 20, "#59677c", anchor="end")

    labels = ["target coordinates", "global lift", "certified relation", "source reduction", "[d]G = Q replay"]
    box_w, gap = 260, 34
    for i, label in enumerate(labels):
        x = 70 + i * (box_w + gap)
        s.append(f'<rect x="{x}" y="170" width="{box_w}" height="82" rx="16" fill="#e5f3ef" stroke="#62a88e" stroke-width="2"/>')
        text(s, x + box_w / 2, 219, label, 20, "#185b45", 700, "middle")
        if i < len(labels) - 1:
            line(s, x + box_w + 5, 211, x + box_w + gap - 7, 211, "#5f8f7f", 3)
            s.append(f'<path d="M {x + box_w + gap - 12} 204 L {x + box_w + gap - 2} 211 L {x + box_w + gap - 12} 218 Z" fill="#5f8f7f"/>')

    panel(s, 70, 290, 1460, 190, "Coordinate-only finite control", "E/F67: y^2 = x^3 + 3x + 5, subgroup order 53, every nonzero target, two identical reports")
    metrics = [("52 / 52", "verified recoveries"), ("0", "error calls"), ("94", "trials and lifts"),
               ("55 / 52", "certified / non-collinear"), ("795.45x", "charged work / rho")]
    for i, (value, label) in enumerate(metrics):
        x = 110 + i * 286
        text(s, x, 408, value, 35, "#147d92" if i < 4 else "#a44a3f", 700)
        text(s, x, 441, label, 18, "#5b687c")
    text(s, 100, 470, "Machinery validation only: the measured work ratio excludes a performance interpretation.", 18, "#8b493f")

    panel(s, 70, 515, 710, 575, "N=8 development screen", "p = 67, 127, 251; 3 base laws; 240 relation/control rows per cell")
    chart(s, 70, 515, 710, 575, n8, "N=8")
    panel(s, 820, 515, 710, 575, "N=12 fresh-curve screen", "p = 509, 1021, 4093; 3 base laws; 552 relation/control rows per cell")
    chart(s, 820, 515, 710, 575, n12, "N=12")

    panel(s, 70, 1125, 1460, 165, "What the ranks show", "Within each panel, all nine cells share one profile; degree-N membership relations are mandatory positive controls")
    text(s, 105, 1233, "Below N", 21, "#536078", 700)
    text(s, 260, 1233, "box rank = matched-control rank at every degree; zero mechanism signals", 22, "#172033")
    text(s, 105, 1268, "At N", 21, "#536078", 700)
    text(s, 260, 1268, "N=8 box/control 120/130; N=12 box/control 276/290: expected membership dependencies", 22, "#172033")

    panel(s, 70, 1325, 710, 390, "The lifting obstacle")
    obstacles = [
        "1  Availability: compatible small-height global points are scarce.",
        "2  Dependence: independent lifted points have few global relations.",
        "3  Usefulness: a relation needs an invertible target coefficient.",
        "Collinear aliases and derived ninth points can carry zero new source",
        "information even when their global certificates are exact.",
    ]
    for i, value in enumerate(obstacles):
        text(s, 105, 1425 + i * 48, value, 20, "#27344a" if i < 3 else "#75483f")

    panel(s, 820, 1325, 710, 390, "Admission gate for the next candidate")
    gates = [
        "Explicit relation in independently selected source points",
        "Exact global certificate; no line or forced-sum explanation",
        "Nonzero invertible target coefficient; coordinate-only replay",
        "Derived full-cost law: o(B) per decomposition or o(sqrt(r)) cold",
        "Fresh sizes and same-target Pollard rho before a speed claim",
    ]
    for i, value in enumerate(gates):
        text(s, 855, 1425 + i * 49, value, 19, "#27344a")

    s.append('<rect x="70" y="1750" width="1460" height="150" rx="22" fill="#fff6e8" stroke="#dfb779" stroke-width="2"/>')
    text(s, 105, 1802, "Xedni decision", 27, "#78511e", 700)
    text(s, 105, 1842, "Keep the lifting E2E machinery; close only the frozen N=8/N=12 construction scopes.", 23, "#423522")
    text(s, 105, 1877, "No new lifting mechanism was found. Archived tensor correctness artifacts follow below.", 23, "#8a4037", 700)
    text(s, 70, 1942, "Xedni sources: raw/{e2e-p67,hilbert,hilbert-n12}; lifting obstruction record. Tensor sources appear below.", 17, "#637087")

    line(s, 70, 1990, 1530, 1990, "#b8c3d2", 2)
    text(s, 70, 2050, "Archived hashed-tensor E2E (excluded from practical search)", 34, "#132238", 700)
    text(s, 70, 2085, "Finite correctness artifacts retained; owner excluded ePrint 2026/3187 from candidate selection", 21, "#5c697d")
    tensor_labels = ["target coordinates", "hashed factor bases", "BTN decomposition", "relations + linear algebra", "certificate replay"]
    for i, label in enumerate(tensor_labels):
        x = 70 + i * (box_w + gap)
        s.append(f'<rect x="{x}" y="2120" width="{box_w}" height="82" rx="16" fill="#e9eef9" stroke="#7896c5" stroke-width="2"/>')
        text(s, x + box_w / 2, 2169, label, 18, "#294f7d", 700, "middle")
        if i < len(tensor_labels) - 1:
            line(s, x + box_w + 5, 2161, x + box_w + gap - 7, 2161, "#6f87a8", 3)
            s.append(f'<path d="M {x + box_w + gap - 12} 2154 L {x + box_w + gap - 2} 2161 L {x + box_w + gap - 12} 2168 Z" fill="#6f87a8"/>')

    tensor_panel(s, 70, 2230, 710, tensor5, "F5: complete six-target control", "order 7 | seed 1 | two identical reports + separate replay")
    tensor_panel(s, 820, 2230, 710, tensor67, "F67: complete 52-target control", "order 53 | seed 20261222 | two identical reports + separate replay")

    panel(s, 70, 2505, 1460, 190, "Why this lead is excluded", "Only Functional finite-size fallback was exercised; practical Recursive admission remains inaccessible")
    text(s, 105, 2610, "Normal admission: root_u = lambda / (128*1024); u = 0 rejects recursion.", 22, "#27344a")
    text(s, 105, 2648, "Owner decision: exclude this asymptotic-only source from practical candidate selection.", 22, "#8a4037", 700)
    text(s, 105, 2680, "Charged steps are diagnostics, not calibrated Xedni comparisons, wall times, or a rho speedup.", 18, "#637087")
    text(s, 70, 2735, "Tensor source: ePrint 2026/3187 | implementation: bindings/rust/hashed-ecdl-tensor | raw/tensor-e2e-{p5,p67}", 17, "#637087")
    text(s, 70, 2770, "Standing: [pcc:unverified]. These panels are archived E2E correctness artifacts, not an active algorithm candidate.", 17, "#637087")

    line(s, 70, 2820, 1530, 2820, "#b8c3d2", 2)
    text(s, 70, 2875, "Active practical lead: static two-chord CNF relation solving", 34, "#132238", 700)
    text(s, 70, 2910, "Native SAT witness replay + independent DRAT checking; unresolved solver admission at s=5", 21, "#5c697d")

    panel(s, 70, 2940, 710, 200, "Full-theory baseline: verified", "planted relation | both CaDiCaL invocations")
    text(s, 105, 3060, "SAT + signed group replay; blocked model UNSAT + DRAT", 18, "#216e4e", 700)
    for i, (name, value) in enumerate([("decisions", 403), ("conflicts", 1070), ("propagations", 781)]):
        xx = 105 + i * 215
        text(s, xx, 3100, f"{value:,}", 25, "#147d92", 700)
        text(s, xx, 3125, name, 15, "#637087")

    panel(s, 820, 2940, 710, 200, "Two-chord candidate: unresolved", "same planted CNF | 300-second admission cap")
    text(s, 855, 3060, "UNKNOWN: CaDiCaL x2 and independent Kissat x1", 19, "#a44a3f", 700)
    text(s, 855, 3100, "CaDiCaL run 1 / 2", 17, "#637087")
    text(s, 855, 3128, f'{compact1["decisions"]:,} / {compact2["decisions"]:,} decisions', 21, "#8a4037", 700)
    text(s, 1270, 3100, "Kissat", 17, "#637087")
    text(s, 1270, 3128, f'{kissat["decisions"]:,} decisions', 21, "#8a4037", 700)

    panel(s, 70, 3170, 1460, 160, "Functional modular-reduction ablation: unresolved", "101,381 vars / 358,310 clauses; no free quotient/remainder; native planted replay passed")
    text(s, 105, 3285, f'UNKNOWN at 300s: {functional["decisions"]:,} decisions; {functional["conflicts"]:,} conflicts; {functional["propagations"]:,} propagations.', 21, "#8a4037", 700)
    text(s, 105, 3318, "Fewer decisions/conflicts, more propagations, no SAT. Next: selector-prioritized functional propagation.", 18, "#27344a")
    text(s, 70, 3365, "Sources: COMPACT-CNF / FUNCTIONAL-CNF / KISSAT protocols; raw/static-two-chord-*; raw/functional-two-chord-*", 17, "#637087")

    line(s, 70, 3415, 1530, 3415, "#b8c3d2", 2)
    text(s, 70, 3470, "Coleman–Lie elliptic-net gauge: no scalar identification", 34, "#132238", 700)
    text(s, 70, 3505, "Formal saturation + single/iterated Coleman ratios + explicit wrong-candidate corrections", 21, "#5c697d")
    panel(s, 70, 3540, 1460, 200, "F67 all-target result", "52/52 evaluated | formal controls 5 and 25 pass | zero errors")
    for i, (value, label) in enumerate([("4 / 52", "linear replay hits"), ("6 / 52", "quadratic replay hits"), ("2,652 / 2,652", "wrong gauge fits")]):
        xx = 105 + i * 455
        text(s, xx, 3660, value, 29, "#147d92" if i < 2 else "#8a4037", 700)
        text(s, xx, 3690, label, 17, "#637087")
    text(s, 105, 3722, "Isolated hits do not recover the panel. Every wrong candidate admits a free formal correction.", 19, "#8a4037", 700)
    text(s, 70, 3770, "Next only an explicit gauge-breaking global/torsion relation with charged cost. Raw SHA-256 7b09cf70…b4646e.", 17, "#637087")
    s.append("</svg>")
    svg = ROOT / "REPORT.svg"
    svg.write_text("\n".join(s) + "\n")
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", str(ROOT / "REPORT.pdf"), str(svg)], check=True)
    subprocess.run(["rsvg-convert", "-f", "png", "-w", "2000", "-o", str(ROOT / "REPORT.png"), str(svg)], check=True)
    print(f"rendered {svg.name}, REPORT.pdf, REPORT.png")


if __name__ == "__main__":
    main()
