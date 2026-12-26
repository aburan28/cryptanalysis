#!/usr/bin/env python3
"""Feasibility bound for the `--comb-once` lever (study hec-combonce-20261208).

This is a SCRATCH feasibility computation, not a measured study result. It reads
the predecessor comb study's committed raw archive
(`../hec-restart-20261207/restart-runs.tar.gz`, the same bytes its independent
fact-check validated) and bounds, from existing evidence, how much time building
the fixed-base restart-comb tables once per run (instead of once per collector
call) could save.

Mechanism (see ../../../../src/highgenus/ic.rs and ../../../../src/highgenus/pipeline.rs):
`RestartComb::new` (ic.rs) builds two `FixedBase` combs from (D1, D2, N, window).
Both collectors (`collect_relations_decomp`, `collect_relations_lp`) build it at
the top of every call; the pipeline's round loop (pipeline.rs, `while rounds <
max_rounds`, max 24 for the decomp+large-prime arm) calls a collector once (or
more) per round. (D1, D2, N, window) are invariant across the run, so every build
produces byte-identical tables. The comb-build additions are counted in
`setup_group_ops` and roll up into `relations.group_ops`.

Per-build cost (group additions): `FixedBase::new` builds `windows = ceil(bits/w)`
rows of `2^w - 1` elements, costing `windows*(2^w - 1)` additions, done for each
of the two combs: `per_build = 2 * ceil(n.bits()/w) * (2^w - 1)`. With w=8 and
n ~ 2^55 at nb 52, per_build = 2 * 7 * 255 = 3570.

Comb-build total per run = setup_group_ops(comb-on) - setup_group_ops(comb-off),
because the step precompute is identical between the two arms and only the comb
differs. builds = comb_total / per_build. comb-once leaves one build, saving
save_ops = comb_total - per_build = (builds - 1) * per_build.

Time bound: save_ops * (measured cost of one group op). The comb study fitted a
stable 3.6-3.8 us per counted group operation at nb 44-52 (both families); comb
additions are the same `curve.add` as the walk, so that is the right unit cost.

Usage:  python3 -I feasbound.py [path/to/restart-runs.tar.gz]
"""
import json
import os
import re
import statistics
import sys
import tarfile
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_ARCHIVE = os.path.join(HERE, "..", "hec-restart-20261207", "restart-runs.tar.gz")
# Current --fast-places engine end-to-end at nb 52 (study hec-profile-20261208,
# merged; the baseline arm for this lever's A/B per the programme brief).
FASTPLACES_E2E_NB52_S = 12.95
PER_OP_US = (3.6, 3.7, 3.8)  # measured per-group-op cost, comb study Disclosure 5/H5
FLOOR_PCT = 2.0  # feasibility floor: below this fraction of end-to-end is a negative result


def getpath(d, *path, default=None):
    cur = d
    for k in path:
        if not isinstance(cur, dict):
            return default
        cur = cur.get(k)
    return cur if cur is not None else default


def main():
    archive = sys.argv[1] if len(sys.argv) > 1 else DEFAULT_ARCHIVE
    rows = {}
    with tempfile.TemporaryDirectory() as td:
        with tarfile.open(archive) as tf:
            tf.extractall(td)
        measured = None
        for base, dirs, _files in os.walk(td):
            if os.path.basename(base) == "measured":
                measured = base
                break
        if measured is None:
            sys.exit("no measured/ directory in archive")
        for fn in os.listdir(measured):
            m = re.match(r"hec_(\d+)_(\d+)_(f14|f2|walk)_w(\d+)_p(\d+)\.json$", fn)
            if not m:
                continue
            nb, seed, fam, w, pas = m.groups()
            if int(pas) != 1:  # pass 1 is the measured stage; pass 2 is the A/A replay
                continue
            try:
                with open(os.path.join(measured, fn)) as f:
                    d = json.load(f)
            except (OSError, ValueError):
                continue
            rows.setdefault((int(nb), seed, fam), {})[int(w)] = d

    hdr = ("nb", "seed", "n.bits", "rel_gops", "setup_off", "setup_on",
           "comb_total", "per_build", "builds", "save_ops", "e2e_s(off-fp)", "rel_s")
    print(" ".join(f"{h:>12}" for h in hdr))
    agg = {k: [] for k in ("save_ops", "comb_total", "rel_gops", "e2e", "rel_s", "builds")}
    for (nb, seed, fam), ws in sorted(rows.items()):
        if fam != "f14" or 0 not in ws or 8 not in ws:
            continue
        d0, d8 = ws[0], ws[8]
        nraw = getpath(d8, "group", "n")
        nbits = int(str(nraw)).bit_length() if nraw is not None else None
        relg = getpath(d8, "relations", "group_ops")
        s0 = getpath(d0, "decomposition", "setup_group_ops")
        s8 = getpath(d8, "decomposition", "setup_group_ops")
        comb_total = s8 - s0 if (s0 is not None and s8 is not None) else None
        per_build = 2 * ((nbits + 7) // 8) * 255 if nbits else None
        builds = comb_total / per_build if (comb_total and per_build) else None
        save_ops = comb_total - per_build if (comb_total and per_build) else None
        e2e = getpath(d8, "seconds_total")
        rels = getpath(d8, "relations", "seconds")
        print(" ".join(f"{v:>12}" for v in (
            nb, seed, nbits, relg, s0, s8, comb_total, per_build,
            f"{builds:.1f}", save_ops, f"{e2e:.3f}", f"{rels:.3f}")))
        if nb == 52:
            agg["save_ops"].append(save_ops)
            agg["comb_total"].append(comb_total)
            agg["rel_gops"].append(relg)
            agg["e2e"].append(e2e)
            agg["rel_s"].append(rels)
            agg["builds"].append(builds)

    med = {k: statistics.median(v) for k, v in agg.items() if v}
    print("\n=== nb 52 f14 medians (comb-study engine, comb on, no fast-places) ===")
    for k in ("builds", "comb_total", "save_ops", "rel_gops", "rel_s", "e2e"):
        if k in med:
            print(f"  {k:12s} {med[k]:.6g}")

    print("\n=== feasibility bound at nb 52 (median over 3 seeds) ===")
    save = med["save_ops"]
    print(f"  comb-once removes (builds-1)*per_build ~= {save:.0f} group additions/run")
    print(f"  = {100*save/med['rel_gops']:.2f}% of relations.group_ops")
    worst = 0.0
    for us in PER_OP_US:
        t = save * us * 1e-6
        f_fp = 100 * t / FASTPLACES_E2E_NB52_S
        f_cs = 100 * t / med["e2e"]
        worst = max(worst, f_fp)
        print(f"  per_op={us}us: time saving ~{t*1000:.1f} ms | "
              f"{f_cs:.3f}% of comb-study e2e ({med['e2e']:.2f}s) | "
              f"{f_fp:.3f}% of fast-places e2e ({FASTPLACES_E2E_NB52_S}s)")
    # Assumption-light ceiling: comb-build ops are a subset of relation group ops,
    # and group-op time is at most all of relations.seconds (physically it is well
    # under half, comb study H5). Report the impossible 100% ceiling for context.
    ceil_100 = 100 * (save / med["rel_gops"]) * med["rel_s"] / FASTPLACES_E2E_NB52_S
    print(f"  assumption-light ceiling (100% of relation time were group ops, impossible): "
          f"{ceil_100:.3f}% of fast-places e2e")
    verdict = "BELOW" if worst < FLOOR_PCT else "AT/ABOVE"
    print(f"\n  VERDICT: worst-case point estimate {worst:.3f}% is {verdict} the {FLOOR_PCT}% floor "
          f"=> {'negative result, no measured stage' if worst < FLOOR_PCT else 'proceed to measure'}")


if __name__ == "__main__":
    main()
