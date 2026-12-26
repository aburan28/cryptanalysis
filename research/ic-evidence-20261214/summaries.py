"""Recompute comparisons from published compact records. No solver runs."""

import json
from math import comb, isclose
from pathlib import Path
from statistics import geometric_mean, mean

folder = Path(__file__).resolve().parent.parent
lift = folder / "lift_window_20261213/evidence"


def read(name):
    files = {
        "control": lift / "control-curve-window.json",
        "lifts": lift / "comparison.json",
        "verdict": lift / "verdict.json",
        "decode": folder / "elliptic_code_decoding_20261213/measurements-summary.json",
    }
    return json.loads(files[name].read_text())


assert sum(bool(r["list_decode"]) for r in read("decode")) == 4
assert len(read("lifts")["cells"]) == 2
for r in read("decode"):
    if not r["list_decode"]:
        continue
    E, L = r["enumerate"], r["list_decode"]
    assert (
        E["relation_count"] == L["relation_count"]
        and E["relations_sha256"] == L["relations_sha256"]
    )
    ew, lw = E["work"], L["work"]
    n, p, k = r["base_size"], r["p"], r["k"]
    assert ew["leaf_comparisons"] == comb(n, k)
    ratio = lw["field_muls"] / (ew["group_adds"] * (5 + 2 * (p - 2).bit_length()))
    inv = lw["field_muls"] / ew["group_adds"]
    print(
        r["name"],
        "equal counts",
        E["relation_count"],
        "L/E counted",
        ratio,
        "L/E wall",
        lw["wall_ms"] / ew["wall_ms"],
        "break-even E unit",
        inv,
    )
for name, c in read("lifts")["cells"].items():
    r = c["by_m"]["2"]
    print(name)
    for i in ("0", "1"):
        hits = sum(r["certified_shift" + i])
        m = sum(r["modp_shift" + i])
        print("shift", i, "hits", hits, "out of", m, "rate", hits / m)
    rho = c["rho_reference"]["mean_s"]
    ratios = [a / b for a, b in zip(r["s_shift1"], c["baseline_s"].values())]
    v = next(x for x in read("verdict")["cells"] if x["id"] == name)
    pair = v["by_m"]["2"]["lead_s"]
    ratio = geometric_mean(x / v["baseline_s"][k] for k, x in pair.items())
    assert isclose(ratio, 1 / r["speedup_geomean_shift1"])
    assert isclose(mean(r["s_shift1"]) / rho, r["lead_s_over_rho_shift1"])
    print(
        "paired penalty",
        ratio,
        "baseline arithmetic mean / rho",
        mean(v["baseline_s"].values()) / rho,
    )
    print("published geometric penalty", 1 / r["speedup_geomean_shift1"])
    print(
        "geomean over baseline",
        geometric_mean(ratios),
        "mean S / rho",
        mean(r["s_shift1"]) / rho,
        "geomean S / rho",
        geometric_mean(r["s_shift1"]) / rho,
        "reported S / rho",
        r["lead_s_over_rho_shift1"],
    )
    z = r["derived"]
    a = z["cells_per_candidate_shift1"] / (
        z["rate_ratio"] or z["rate_ratio_lower_bound"]
    )
    print(
        "cells comparison",
        a,
        "upper bound",
        z["cost_per_certified_ratio_is_upper_bound"],
    )
    assert isclose(a, z["cost_per_certified_ratio"])
    for k in range(3, 10):
        cell = c["by_m"][str(k)]
        assert sum(cell["certified_shift1"] + cell["certified_shift0"]) == 0
        assert cell["modp_shift0"] == cell["modp_shift1"]
w = read("control")["windows"]
print(
    "Control solved counts",
    w["0"]["solved"],
    w["1"]["solved"],
    "ratio shift0/shift1",
    w["0"]["s_geomean"] / w["1"]["s_geomean"],
    "rho ratio shift1",
    w["1"]["s_over_rho_geomean"],
)
