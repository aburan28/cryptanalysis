#!/usr/bin/env python3
"""Structural validation of the folded-relation Picard campaign."""
import argparse
import hashlib
import json
from pathlib import Path


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", type=Path, required=True)
    ap.add_argument("--summary", type=Path, required=True)
    ap.add_argument("--replay", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    rows = [json.loads(line) for line in args.raw.read_text().splitlines()]
    summary = json.loads(args.summary.read_text())
    replay = json.loads(args.replay.read_text())
    checks = []

    def check(name, ok, detail):
        checks.append({"name": name, "pass": bool(ok), "detail": detail})

    keys = [(r["requested_nbits"], r["replicate"], r["repetition"], r["arm"]) for r in rows]
    check("rows_120", len(rows) == 120, len(rows))
    check("unique_cells", len(set(keys)) == 120, len(set(keys)))
    check("exit_zero", all(r["exit"] == 0 and not r["timed_out"] for r in rows), "120 processes")
    check("logs_verified", all(r["report"]["index_calculus"]["verified"] is True and r["report"]["index_calculus"]["matches_planted"] is True for r in rows), "120 planted matches")
    paired = True
    deterministic = True
    folded = True
    reduced_rows = True
    one_round = True
    for nb in (18, 21, 24, 27):
        for rep in ("r0", "r1", "r2"):
            cell = {}
            for arm in ("baseline", "reduced"):
                rs = [r for r in rows if r["requested_nbits"] == nb and r["replicate"] == rep and r["arm"] == arm]
                cell[arm] = rs
                if len(rs) != 5:
                    deterministic = False
                    continue
                reports = [r["report"] for r in rs]
                for path in (("group", "n"), ("index_calculus", "group_ops"), ("relations", "total"), ("linear_algebra", "rounds")):
                    deterministic &= len({r[path[0]][path[1]] for r in reports}) == 1
                deterministic &= len({r["linear_algebra"]["stats"]["mulmods"] for r in reports}) == 1
                for r in reports:
                    folded &= r["linear_algebra"]["stats"]["columns_in"] < r["factor_base"]["size"]
                if arm == "reduced":
                    one_round &= all(r["linear_algebra"]["rounds"] == 1 for r in reports)
            if all(len(cell[a]) == 5 for a in ("baseline", "reduced")):
                b, c = cell["baseline"][0]["report"], cell["reduced"][0]["report"]
                paired &= b["group"]["n"] == c["group"]["n"]
                paired &= b["instance"] == c["instance"]
                paired &= b["shape"] == c["shape"]
                reduced_rows &= c["relations"]["total"] < b["relations"]["total"]
    check("paired_instances", paired, "same N, instance and curve shape")
    check("deterministic_counts", deterministic, "five repetitions per cell")
    check("both_arms_folded", folded, "LA columns below factor-base size")
    check("reduced_rows", reduced_rows, "candidate fewer rows in all 12 cells")
    check("one_round", one_round, "candidate one LA round in all 60 runs")
    check("summary_gate", summary.get("all_verified") is True and summary.get("raw_runs") == 120, summary.get("all_verified"))
    check("semantic_replays", replay.get("all_match") is True and len(replay.get("results", [])) == 4, "21/27-bit baseline/reduced pairs")
    doc = {
        "schema": "picard-fold-relations-validation/v1",
        "all_pass": all(c["pass"] for c in checks),
        "checks": checks,
        "pins": {"raw_sha256": sha256(args.raw), "summary_sha256": sha256(args.summary), "replay_sha256": sha256(args.replay)},
        "standing": "producer structural validation; not independent PCC verification",
        "pcc": "unverified",
    }
    args.out.write_text(json.dumps(doc, indent=2) + "\n")
    print(json.dumps(doc, indent=2))
    if not doc["all_pass"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
