import csv
import itertools
import statistics
import sys
from collections import defaultdict
from pathlib import Path


ARMS = ("torus", "random", "rho", "bsgs")
TIME = {"base_ns", "prep_ns", "solve_ns"}
CELLS = list(itertools.product((8191, 131071), (4, 5), range(2, 10)))


def load(directory):
    with (directory / "timing.tsv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert all(None not in row and all(value is not None for value in row.values()) for row in rows)
    grouped = defaultdict(list)
    keys = set()
    for row in rows:
        p, d, m, panel, trial, repeat = (
            int(row[key]) for key in ("p", "depth", "summands", "panel", "trial", "repeat")
        )
        arm = row["arm"]
        assert (p, d, m) in CELLS and 0 <= panel < 2 and 0 <= trial < 12
        assert repeat in (0, 1) and arm in ARMS
        key = (p, d, m, panel, trial, arm)
        assert (key, repeat) not in keys
        keys.add((key, repeat))
        assert (row["status"] == "ok") == bool(row["scalar"])
        grouped[key].append(row)
    assert len(rows) == len(CELLS) * 24 * 2 * len(ARMS)
    return rows, grouped


def median(xs):
    return statistics.median(xs) if xs else None


def as_text(value, scale=1):
    return "—" if value is None else f"{value / scale:.2f}"


def compare_panel(groups, cell, panel, arm):
    ratios = []
    for trial in range(12):
        a, b = (groups[(*cell, panel, trial, name)] for name in ("torus", arm))
        if all(row["status"] == "ok" for row in a + b):
            totals = [sum(int(row["prep_ns"]) + int(row["solve_ns"]) for row in pair)
                      for pair in (a, b)]
            ratios.append(totals[1] / totals[0])
    return median(ratios), sum(ratio > 1 for ratio in ratios), len(ratios)


def passes(result):
    ratio, wins, complete = result
    return complete == 12 and ratio > 1.10 and wins >= 9


def summarize(paths):
    original, replay = paths
    for name in ("fixtures.tsv", "certificates.tsv"):
        assert (original / name).read_bytes() == (replay / name).read_bytes(), name
    runs = [load(path) for path in paths]
    for rows_a, rows_b in zip(runs[0][0], runs[1][0], strict=True):
        assert {k: v for k, v in rows_a.items() if k not in TIME} == {
            k: v for k, v in rows_b.items() if k not in TIME
        }
    print(f"Verified frozen replay across {len(runs[0][0])} calls per execution.")
    print()
    print("| p | Depth | Columns | m | Torus cold µs | Random cold µs | Rho cold µs | BSGS cold µs | Torus complete | Random complete |")
    print("| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    primary = None
    passing = {arm: [] for arm in ARMS[1:]}
    for cell in CELLS:
        groups = runs[0][1]
        rows = {arm: [row for key, batch in groups.items()
                      if key[:3] == cell and key[-1] == arm for row in batch] for arm in ARMS}
        widths = {row["columns"] for batch in rows.values() for row in batch}
        assert len(widths) == 1
        successful = {arm: [row for row in rows[arm] if row["status"] == "ok"] for arm in ARMS}
        times = [median([int(row["prep_ns"]) + int(row["solve_ns"]) for row in successful[arm]])
                 for arm in ARMS]
        print("|", " | ".join(map(str, [*cell[:2], widths.pop(), cell[2],
                    *(as_text(value, 1_000) for value in times),
                    *(f"{len(successful[arm])}/48" for arm in ARMS[:2])])), "|")
        panel_results = {
            arm: [[compare_panel(group, cell, panel, arm) for panel in range(2)]
                  for _, group in runs] for arm in ARMS[1:]
        }
        for arm, values in panel_results.items():
            if all(passes(panel) for launch in values for panel in launch):
                passing[arm].append(cell)
        if cell == (131071, 5, 5):
            primary = panel_results
    print()
    print("Primary cell paired ratios and wins, with hits over completed comparisons")
    for arm, results in primary.items():
        print(arm, " / ".join(", ".join(f"{as_text(ratio)}× {wins}/{count}"
                                       for ratio, wins, count in panels) for panels in results))
    print()
    print("Cells passing both panels in both runs")
    for arm, cells in passing.items():
        print(arm, cells)
    for i, (rows, _) in enumerate(runs, 1):
        tally = {arm: sum(row["arm"] == arm and row["status"] == "ok" for row in rows)
                 for arm in ARMS}
        print(f"Execution {i} successes", tally)


if __name__ == "__main__":
    summarize(list(map(Path, sys.argv[1:])))
