#!/usr/bin/env python3
"""External memory sampler for the A2 reruns (observation only; it does not
touch the sweep).  Every INTERVAL seconds, while the launcher PID lives, it
appends one line and fsyncs it, so the last line before a container loss
survives on disk:

    utc  pilot_pids  pilot_rss_gib  mem_available_gib  loadavg_1m

Added 2026-12-03 after two rerun losses at the same row (see
runs/LEAD-pkm-rr-presentation-20261202/20261203T134323Z-phase1/ABORTED.md).
Usage: mem_sampler.py <launcher-pid> <out-file> [interval-s]
"""
import datetime as dt
import os
import sys
import time


def rss_kib(pid):
    try:
        with open(f"/proc/{pid}/status") as f:
            for line in f:
                if line.startswith("VmRSS:"):
                    return int(line.split()[1])
    except OSError:
        pass
    return 0


def pilots():
    out = []
    for d in os.listdir("/proc"):
        if d.isdigit():
            try:
                with open(f"/proc/{d}/comm") as f:
                    if f.read().strip() == "pkm_tower_pilot":
                        out.append(int(d))
            except OSError:
                pass
    return sorted(out)


def mem_available_kib():
    with open("/proc/meminfo") as f:
        for line in f:
            if line.startswith("MemAvailable:"):
                return int(line.split()[1])
    return -1


def main():
    launcher, out = int(sys.argv[1]), sys.argv[2]
    interval = float(sys.argv[3]) if len(sys.argv) > 3 else 10.0
    fd = os.open(out, os.O_WRONLY | os.O_CREAT | os.O_APPEND, 0o644)
    while os.path.exists(f"/proc/{launcher}"):
        ps = pilots()
        rss = sum(rss_kib(p) for p in ps)
        line = "%s %s %.3f %.3f %s\n" % (
            dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            ",".join(map(str, ps)) or "-", rss / 2**20, mem_available_kib() / 2**20,
            open("/proc/loadavg").read().split()[0])
        os.write(fd, line.encode())
        os.fsync(fd)
        time.sleep(interval)
    os.write(fd, b"# launcher exited\n")
    os.fsync(fd)
    os.close(fd)


if __name__ == "__main__":
    main()
