#!/usr/bin/env python3
"""Run one command under a memory ceiling and record wall time and peak RSS.

Usage: watch.py --ceiling-gib G --wall S --status OUT.json -- CMD...

Polls the summed RSS of the process tree every 0.2 s (/proc), kills the tree
at the ceiling or the wall budget, and writes a status JSON shaped like the
lead-sweep runner's cell status (status, exit_code, wall_seconds,
peak_rss_gib, killed_by, memory_ceiling_gib, wall_budget_seconds, cmd).
"""
import json
import os
import signal
import subprocess
import sys
import time


def tree(pid):
    out, todo = [], [pid]
    while todo:
        q = todo.pop()
        out.append(q)
        try:
            with open(f"/proc/{q}/task/{q}/children") as f:
                todo += [int(x) for x in f.read().split()]
        except OSError:
            pass
    return out


def rss_bytes(pids):
    total = 0
    for q in pids:
        try:
            with open(f"/proc/{q}/statm") as f:
                total += int(f.read().split()[1]) * os.sysconf("SC_PAGE_SIZE")
        except OSError:
            pass
    return total


def main():
    a = sys.argv[1:]
    i = a.index("--")
    opts, cmd = a[:i], a[i + 1:]
    o = dict(zip(opts[::2], opts[1::2]))
    ceiling = float(o["--ceiling-gib"])
    wall = float(o["--wall"])
    t0 = time.monotonic()
    proc = subprocess.Popen(cmd, start_new_session=True)
    peak, killed_by = 0, None
    while proc.poll() is None:
        peak = max(peak, rss_bytes(tree(proc.pid)))
        el = time.monotonic() - t0
        if peak > ceiling * 2**30:
            killed_by = "memory_ceiling"
        elif el > wall:
            killed_by = "wall_budget"
        if killed_by:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            break
        time.sleep(0.2)
    el = time.monotonic() - t0
    status = {"memory_ceiling": "oom_killed", "wall_budget": "timeout"}.get(killed_by, "ok" if proc.returncode == 0 else "error")
    rec = {"status": status, "exit_code": proc.returncode, "wall_seconds": round(el, 3),
           "peak_rss_gib": round(peak / 2**30, 4), "killed_by": killed_by,
           "memory_ceiling_gib": ceiling, "wall_budget_seconds": wall, "cmd": cmd}
    with open(o["--status"], "w") as f:
        json.dump(rec, f, indent=2)
        f.write("\n")
    print(json.dumps({k: rec[k] for k in ("status", "wall_seconds", "peak_rss_gib", "killed_by")}))
    return 0 if status == "ok" else 1


if __name__ == "__main__":
    sys.exit(main())
