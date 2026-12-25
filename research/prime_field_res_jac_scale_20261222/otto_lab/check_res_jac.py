#!/usr/bin/env python3
"""Otto certificate checker for RES-JAC-SCALE-N3-N5-20261222.

stdin: {"params": {}, "artifact": {"results_path": "../results.json", "results_sha256": "..."}}
stdout: {"status": "accept"|"reject", "detail": "..."}
"""
import hashlib
import json
import sys
from pathlib import Path


def main() -> int:
    req = json.load(sys.stdin)
    art = req.get("artifact", {})
    lab_dir = Path(__file__).resolve().parent
    rel = art.get("results_path", "../results.json")
    path = (lab_dir / rel).resolve()
    if not path.is_file():
        print(json.dumps({"status": "reject", "detail": f"missing results file: {path}"}))
        return 0

    raw = path.read_bytes()
    digest = hashlib.sha256(raw).hexdigest()
    expected = art.get("results_sha256")
    if expected and digest != expected:
        print(json.dumps({"status": "reject", "detail": f"sha256 mismatch: {digest} != {expected}"}))
        return 0

    data = json.loads(raw.decode("utf-8"))
    if data.get("experiment_id") != "RES-JAC-SCALE-N3-N5-20261222":
        print(json.dumps({"status": "reject", "detail": "wrong experiment_id"}))
        return 0

    pa = data["part_a_n3"]
    pb = data["part_b_n5"]
    allowed = {"(1,1,3,3)", "(1,1,6)", "(1,3,3)", "(1,6)", "(2,3,3)", "(2,6)"}
    total_slice = 0
    for q in (5, 7, 11, 13):
        h = pa[f"q{q}_hyperelliptic"]
        pq = pa[f"q{q}_plane_quartic"]
        if h["odd_match_curves"] != 0 or h["parity_violations"] != 0:
            print(json.dumps({"status": "reject", "detail": f"q={q} hyper odd match"}))
            return 0
        if not set(h["slice_patterns"].keys()).issubset(allowed):
            print(json.dumps({"status": "reject", "detail": f"q={q} unexpected pattern"}))
            return 0
        if sum(h["slice_patterns"].values()) != h["slice_a1a2_zero"]:
            print(json.dumps({"status": "reject", "detail": f"q={q} slice pattern sum mismatch"}))
            return 0
        if not (pq["even_match_curves"] > 0 and pq["odd_match_curves"] > 0):
            print(json.dumps({"status": "reject", "detail": f"q={q} quartic missing parity"}))
            return 0
        total_slice += h["slice_a1a2_zero"]

    q13_dens = pa["q13_plane_quartic"]["slice_density"]
    if q13_dens > 0.01:
        print(json.dumps({"status": "reject", "detail": f"q=13 quartic density {q13_dens} > 0.01"}))
        return 0
    if data["falsifier"]["triggered"] is not False:
        print(json.dumps({"status": "reject", "detail": "falsifier triggered flag mismatch"}))
        return 0
    if pb["q2_artin_schreier"]["weil_matches"] != 0 or pb["q3_hyperelliptic"]["weil_matches"] <= 0:
        print(json.dumps({"status": "reject", "detail": "part_b_n5 invariant mismatch"}))
        return 0

    print(
        json.dumps(
            {
                "status": "accept",
                "detail": (
                    f"verified {total_slice} odd-q hyperelliptic slice curves in 4-partition family, "
                    f"0 odd matches, q13 quartic density={q13_dens:.6f} <= 0.01, sha256={digest[:16]}"
                ),
            }
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
