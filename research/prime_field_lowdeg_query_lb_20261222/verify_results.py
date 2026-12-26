#!/usr/bin/env python3
"""Self-contained Otto certificate verifier for LOWDEG-QUERY-LOWER-BOUND-20261222."""

import hashlib
import json
import sys
from pathlib import Path


def main() -> int:
    here = Path(__file__).resolve().parent
    res_path = here / "results.json"
    if not sys.stdin.isatty():
        raw = sys.stdin.read().strip()
        if raw:
            msg = json.loads(raw)
            art = msg.get("artifact", {})
            if "results_sha256" in art:
                digest = hashlib.sha256(res_path.read_bytes()).hexdigest()
                if digest != art["results_sha256"]:
                    print(json.dumps({"status": "reject", "detail": f"sha256 mismatch: {digest}"}))
                    return 0
    res = json.loads(res_path.read_text())

    assert res["experiment_id"] == "LOWDEG-QUERY-LOWER-BOUND-20261222"
    curves = res["curves"]
    assert len(curves) == 5, f"expected 5 curves, got {len(curves)}"

    f = res["falsifier"]
    assert f["falsified"] is False
    assert f["f1_low_d_interp"] is False
    assert f["f2_triggered"] is False
    assert f["f2_low_d_trace_primes"] == 0

    for c in curves:
        r = c["r"]
        bi = c["bivariate_interp"]
        for key in ["k", "k_mod_2", "k_mod_3", "half", "null_perm"]:
            assert bi[key]["d_rr"] == r, f"{c['label']} {key}: {bi[key]['d_rr']} != {r}"
        if c["kind"] == "anomalous":
            assert bi["k"]["deg_a"] == -1, "expected A(x)=0 on anomalous curve"
        else:
            assert bi["k"]["deg_a"] == 0, f"expected constant A(x) on ordinary curve {c['label']}"
        u = c["univariate_interp"]
        m = u["m"]
        for key in ["k", "k_mod_2", "k_mod_3", "half", "null_perm"]:
            assert u[key] == m - 1, f"{c['label']} univar {key}: {u[key]} != {m - 1}"
        assert c["annihilator_d1_16_max_dim"] == 0
        for t in c["monomial_traces"]:
            assert t["curve_def_mean"] == 0.0
            assert t["null_def_mean"] == 0.0
            assert t["curve_only_def_mean"] == 0.0
            assert t["planted_def"] >= 1
        l2 = c["lattice"]["d2_gauss"]
        l3 = c["lattice"]["d3_lll"]
        assert abs(l2["z_curve"]) < 3.0
        assert abs(l3["z_curve"]) < 3.0
        assert l2["z_planted"] < -10.0
        assert l3["z_planted"] < -10.0

    print(json.dumps({
        "status": "accept",
        "detail": "all 5 curves saturate d_RR=r, deg_uni=m-1, 0 annihilators, 0 trace syzygies, lattice |z|<3.0"
    }))
    return 0


if __name__ == "__main__":
    sys.exit(main())
