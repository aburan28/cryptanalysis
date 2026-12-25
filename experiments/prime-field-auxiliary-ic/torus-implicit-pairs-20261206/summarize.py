import csv
import statistics
import sys
from collections import defaultdict
from pathlib import Path


ARMS = ("quartic", "scan", "index", "random", "rho", "bsgs", "orbit-bsgs")
TIME = {"base_ns", "prep_ns", "solve_ns"}
CELLS = ((8191, 21), (8191, 42), (8191, 126))


def load(directory):
    with (directory / "timing.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    grouped = defaultdict(list)
    keys = set()
    for row in rows:
        assert None not in row and all(value is not None for value in row.values())
        p, degree, panel, trial, repeat = (
            int(row[key]) for key in ("p", "degree", "panel", "trial", "repeat")
        )
        arm = row["arm"]
        assert (p, degree) in CELLS and 0 <= panel < 2 and 0 <= trial < 16
        assert repeat in (0, 1) and arm in ARMS
        key = (p, degree, panel, trial, arm)
        assert (key, repeat) not in keys
        keys.add((key, repeat))
        assert (row["status"] == "ok") == bool(row["scalar"])
        grouped[key].append(row)
    assert len(rows) == len(CELLS) * 32 * 2 * len(ARMS)
    return rows, grouped


def time_ns(row):
    return int(row["prep_ns"]) + int(row["solve_ns"])


def paired(groups, cell, panel, comparator):
    ratios = []
    for trial in range(16):
        a, b = (groups[(*cell, panel, trial, arm)] for arm in ("quartic", comparator))
        if all(row["status"] == "ok" for row in a + b):
            ratios.append(sum(map(time_ns, b)) / sum(map(time_ns, a)))
    return statistics.median(ratios) if ratios else 0, sum(x > 1 for x in ratios), len(ratios)


def summarize(paths):
    original, replay = paths
    for file in ("fixtures.tsv", "certificates.tsv"):
        assert (original / file).read_bytes() == (replay / file).read_bytes()
    runs = [load(path) for path in paths]
    for a, b in zip(runs[0][0], runs[1][0], strict=True):
        assert {k: v for k, v in a.items() if k not in TIME} == {
            k: v for k, v in b.items() if k not in TIME
        }
    print(f"Verified {len(runs[0][0])} calls per execution.")
    print()
    print("| Torus order | Columns | Ratios | Indexed pairs | Quartic µs | Scan µs | Index µs | Random µs | Rho µs | BSGS µs | Orbit BSGS µs |")
    print("| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for cell in CELLS:
        rows = {arm: [row for key, calls in runs[0][1].items()
                      if key[:2] == cell and key[-1] == arm for row in calls] for arm in ARMS}
        columns = {int(row["columns"]) for calls in rows.values() for row in calls}
        ratios = {int(row["ratios"]) for row in rows["quartic"]}
        pairs = {arm: {int(row["pairs"]) for row in rows[arm]} for arm in ARMS[:4]}
        assert len(columns) == len(ratios) == 1 and all(len(v) == 1 for v in pairs.values())
        assert pairs["index"] == pairs["random"]
        assert pairs["quartic"] == pairs["scan"] == {0}
        times = [list(time_ns(row) for row in rows[arm] if row["status"] == "ok") for arm in ARMS]
        medians = [f"{statistics.median(v)/1000:.2f}" if v else "—" for v in times]
        print("|", " | ".join(map(str, [cell[1], columns.pop(), ratios.pop(),
                                       pairs["index"].pop(), *medians])), "|")
    print()
    print("Paired median speedups and wins for panel A, panel B / replay A, replay B.")
    for cell in CELLS:
        for arm in ARMS[1:]:
            cases = [paired(group, cell, panel, arm)
                     for _, group in runs for panel in (0, 1)]
            passed = all(ratio > 1.10 and wins >= 12 and complete == 16
                         for ratio, wins, complete in cases)
            print(*cell, arm, ", ".join(f"{ratio:.2f}× {wins}/{n}" for ratio, wins, n in cases),
                  "PASS" if passed else "")
    for i, (rows, _) in enumerate(runs, 1):
        successes = {arm: sum(row["arm"] == arm and row["status"] == "ok" for row in rows)
                     for arm in ARMS}
        print(f"Execution {i} successes", successes)


if __name__ == "__main__":
    summarize(list(map(Path, sys.argv[1:])))
