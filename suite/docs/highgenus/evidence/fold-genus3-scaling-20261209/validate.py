#!/usr/bin/env python3
"""Independent structural validation of the selected Picard campaign evidence."""
import argparse
import hashlib
import json
from pathlib import Path


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def load(path: Path):
    return [json.loads(line) for line in path.read_text().splitlines()]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--original", type=Path, required=True)
    ap.add_argument("--amendment", type=Path, required=True)
    ap.add_argument("--selected", type=Path, required=True)
    ap.add_argument("--summary", type=Path, required=True)
    ap.add_argument("--replay", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    original, amended, selected = load(args.original), load(args.amendment), load(args.selected)
    summary = json.loads(args.summary.read_text())
    replay = json.loads(args.replay.read_text())
    checks = []

    def check(name, ok, detail):
        checks.append({"name": name, "pass": bool(ok), "detail": detail})

    check("original_rows", len(original) == 120, len(original))
    check("original_27bit_refusals", sum(r["requested_nbits"] == 27 and r["exit"] == 1 for r in original) == 30, "30 retained admission refusals")
    check("amended_rows", len(amended) == 30 and all(r["requested_nbits"] == 27 for r in amended), len(amended))
    expected = [r for r in original if r["requested_nbits"] != 27] + amended
    check("selection_exact", selected == expected, "original 18/21/24 plus amended 27")
    keys = [(r["requested_nbits"], r["replicate"], r["repetition"], r["arm"]) for r in selected]
    check("unique_selected_cells", len(set(keys)) == 120, len(set(keys)))
    check("selected_exit_zero", all(r["exit"] == 0 and not r["timed_out"] for r in selected), "120 processes")
    check("selected_logs", all(r["report"]["index_calculus"]["verified"] is True and r["report"]["index_calculus"]["matches_planted"] is True for r in selected), "120 verified and planted matches")
    paired = True
    deterministic = True
    fold_ok = True
    for nb in (18, 21, 24, 27):
        for rep in ("r0", "r1", "r2"):
            for arm in ("fold", "nofold"):
                rs = [r for r in selected if r["requested_nbits"] == nb and r["replicate"] == rep and r["arm"] == arm]
                if len(rs) != 5:
                    deterministic = False
                    continue
                reports = [r["report"] for r in rs]
                for key in ("n", "n_bits"):
                    deterministic &= len({r["group"][key] for r in reports}) == 1
                for key in ("group_ops",):
                    deterministic &= len({r["index_calculus"][key] for r in reports}) == 1
                deterministic &= len({r["linear_algebra"]["stats"]["mulmods"] for r in reports}) == 1
                for r in reports:
                    fb = r["factor_base"]["size"]
                    cols = r["linear_algebra"]["stats"]["columns_in"]
                    fold_ok &= (cols < fb if arm == "fold" else cols == fb)
            f = next(r for r in selected if r["requested_nbits"] == nb and r["replicate"] == rep and r["arm"] == "fold")
            n = next(r for r in selected if r["requested_nbits"] == nb and r["replicate"] == rep and r["arm"] == "nofold")
            paired &= f["report"]["group"]["n"] == n["report"]["group"]["n"]
            paired &= f["report"]["instance"] == n["report"]["instance"]
            paired &= f["report"]["shape"] == n["report"]["shape"]
    check("paired_public_instances", paired, "N, instance and curve shape identical in each F/N cell")
    check("deterministic_counts", deterministic, "five repetitions have identical mathematical counts")
    check("fold_matrix_witness", fold_ok, "folded LA columns < factor base; unfolded LA columns = factor base")
    check("summary_gate", summary.get("all_verified") is True and summary.get("raw_runs") == 120, summary.get("all_verified"))
    check("semantic_replays", replay.get("all_match") is True and len(replay.get("results", [])) == 4, "21-bit original and 27-bit amended F/N pairs")
    doc = {
        "schema": "picard-fold-scaling-validation/v1",
        "all_pass": all(c["pass"] for c in checks),
        "checks": checks,
        "pins": {
            "original_sha256": sha256(args.original),
            "amendment_sha256": sha256(args.amendment),
            "selected_sha256": sha256(args.selected),
            "summary_sha256": sha256(args.summary),
            "replay_sha256": sha256(args.replay),
        },
        "standing": "producer structural validation; not independent PCC verification",
        "pcc": "unverified",
    }
    args.out.write_text(json.dumps(doc, indent=2) + "\n")
    print(json.dumps(doc, indent=2))
    if not doc["all_pass"]:
        raise SystemExit(2)


if __name__ == "__main__":
    main()
