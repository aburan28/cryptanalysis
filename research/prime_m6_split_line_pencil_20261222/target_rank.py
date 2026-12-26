#!/usr/bin/env python3
"""Post-freeze per-Q native rank diagnostic in single-target column spaces."""
import json
from pathlib import Path

from audit import rank_mod

HERE = Path(__file__).resolve().parent


def main():
    selection = json.loads((HERE / "selection.json").read_text())["selection"]
    panels = [json.loads((HERE / f"candidate-{phase}.json").read_text())
              for phase in ("dev", "holdout")]
    candidates = {row["p"]: row for panel in panels for row in panel["curves"]}
    out = []
    for selected in selection:
        p, r, n = selected["p"], selected["r"], selected["N"]
        row = candidates[p]
        for arm in ("structured", "random"):
            base = [tuple(P) for P in selected[f"{arm}_base"]]
            known = []
            if arm == "structured":
                for fiber in selected["fibers"]:
                    vec = [0] * (n + 1)
                    for P in fiber["points"]:
                        vec[base.index(tuple(P))] += 1
                    known.append(vec)
            for target in range(4):
                data = [q for q in row["probes"] if q["target"] == target]
                assert len(data) == 256
                rows = list(known)
                hits = 0
                for q in data:
                    hit = q["arms"][arm]
                    if not hit["hit"]:
                        continue
                    hits += 1
                    vec = [0] * (n + 1)
                    for idx in hit["ids"]:
                        vec[idx] += 1
                    vec[n] = -1
                    rows.append(vec)
                rank = rank_mod(rows, r)
                unit_q = [0] * n + [1]
                target_determined = rank_mod(rows + [unit_q], r) == rank
                out.append({"p": p, "r": r, "N": n, "K": selected["K"],
                            "arm": arm, "target": target, "hits": hits,
                            "known_rank": rank_mod(known, r),
                            "single_target_native_rank": rank,
                            "single_target_columns": n + 1,
                            "target_determined_by_rows": target_determined})
    assert len(out) == 32
    (HERE / "target-rank.json").write_text(json.dumps(out, indent=2) + "\n")
    for p in sorted({row["p"] for row in out}):
        for arm in ("structured", "random"):
            rows = [row for row in out if row["p"] == p and row["arm"] == arm]
            print(json.dumps({"p": p, "arm": arm,
                              "hits": [row["hits"] for row in rows],
                              "ranks": [row["single_target_native_rank"] for row in rows],
                              "determined": [row["target_determined_by_rows"]
                                             for row in rows]}), flush=True)


if __name__ == "__main__":
    main()
