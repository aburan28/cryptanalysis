#!/usr/bin/env python3
"""Tables for `ic hec sweep` with the run options (workspace goal item 30).
Usage: table.py <before dir> <after dir> <item-29 replay dir> <item-29 after dir>
[<restart before dir> <restart after dir> [<inspect before dir> <inspect after dir>]].
Local checks, not benchmark records. [pcc:unverified]"""
import json
import sys
from pathlib import Path


def load(d, name):
    return json.loads((Path(d) / f"{name}.json").read_text())


def summary(d):
    out = {}
    for line in (Path(d) / "summary.tsv").read_text().splitlines():
        name, code, secs, args = line.split("\t", 3)
        out[name] = (int(code), float(secs), args)
    return out


def fmt(x, nd=0):
    if x is None:
        return "—"
    if isinstance(x, float):
        return f"{x:,.{nd}f}".replace(",", " ")
    if isinstance(x, int):
        return f"{x:,}".replace(",", " ")
    return str(x)


def default_check(before, after):
    a, b = load(before, "default"), load(after, "default")
    shared = diffs = 0
    for x, y in zip(a["rows"], b["rows"]):
        for k, v in x.items():
            if k == "seconds":
                continue
            shared += 1
            if y.get(k) != v:
                diffs += 1
                print(f"- DIFF {x['model']} g{x['genus']} {k}: {v} → {y.get(k)}")
    new = sorted(set(b["rows"][0]) - set(a["rows"][0]))
    print(f"Default sweep: {len(a['rows'])} rows in each arm ({a['cells_run']} run, "
          f"{a['cells_skipped']} skipped); {shared} shared row values, {diffs} differ "
          f"(the time of each cell left out). All verified: {a['all_verified']} → {b['all_verified']}.")
    print(f"New row fields: {', '.join(f'`{k}`' for k in new)}.")


def sweep_table(after, names):
    print("| sweep | model | g | status | solver | order source | N bits | FB | IC + order phase group ops "
          "| order-phase mulmods | native mulmods | IC / rho at 0 / 0.1 / 1 GAE | band | seconds_total |")
    print("|:--|:--|--:|:--|:--|:--|--:|--:|--:|--:|--:|:--|:--|--:|")
    for name in names:
        s = load(after, name)
        for r in s["rows"]:
            if r["status"] == "skipped":
                print(f"| `{name}` | {r['model']} | {r['genus']} | skipped: {r['reason'][:70]} "
                      "| | | | | | | | | | |")
                continue
            if r["status"] == "failed" and "solver" not in r:
                print(f"| `{name}` | {r['model']} | {r['genus']} | FAILED: {r.get('reason', '')[:70]} "
                      "| | | | | | | | | | |")
                continue
            src = (r["order_source"] or "")
            src = ("lattice" if src.startswith("relation lattice") else src.split(" ")[0])
            ok = r["status"] == "complete" and r["ic_matches_planted"]
            band = r["ic_over_rho_at_0_01_1_gae"]
            band = " / ".join(f"{x:.2f}" for x in band) if band else "—"
            fb = r["factor_base"]
            if r["lattice_fallbacks"]:
                fb = f"{fb} (bound {r['bound']}, after {r['lattice_fallbacks'][0]['bound']})"
            model = r["model"] + (f" m={r['m']}" if r["model"] == "superelliptic" else "")
            solver = r["solver"]
            if solver != "direct":
                # ph_ic_digits: the digits of the index-calculus method's
                # pass; ph_ic_sub_runs: those solved by an IC sub-run (the
                # others by baby-step giant-step, as in the rho pass).
                solver += f" ({r['ph_ic_digits']} digits, {r['ph_ic_sub_runs']} by IC)"
            print(f"| `{name}` | {model} "
                  f"| {r['genus']} | {'verified' if ok else 'NOT VERIFIED'} | {solver} "
                  f"| {src} | {r['n_bits']} | {fmt(fb)} | {fmt(r['ic_group_ops'])} "
                  f"| {fmt(r['order_phase_mulmods'])} | {fmt(r['ic_native_mulmods'])} | {band} "
                  f"| {r['band_order'] or '—'} | {fmt(r['seconds_total'], 2)} |")
        b = s["band"]
        print(f"| `{name}` | band: {b['rows_ic_above_rho']} above, {b['rows_ic_below_rho']} below, "
              f"{b['rows_not_ranked']} not ranked | | | | | | | | | | | | |")


def fallback(after):
    r = load(after, "fallback-run")
    ic = r["index_calculus"]
    f = ic["lattice_fallbacks"][0]
    print(f"- `fallback-run`: status {r['status']}, recovered the planted logarithm: "
          f"{ic['matches_planted']}; bound {r['plan']['bound']} (`bound_source` "
          f"{r['plan']['bound_source']}, `automatic_bound` {r['plan'].get('automatic_bound')}) "
          f"after bound {f['bound']} failed "
          f"({f['places']} places, {f['relations']} relations, {fmt(f['group_ops'])} group operations, "
          f"{fmt(f['field_ops']['mul'])} products, {fmt(f['mulmods'])} mulmods, {f['seconds']:.2f} s). "
          f"Index calculus: {fmt(ic['group_ops'])} group operations, of which the order phase "
          f"{fmt(r['group']['order_phase']['group_ops'])}; seconds_total {r['seconds_total']:.2f}.")
    e = load(after, "fallback-given")
    print(f"- `fallback-given` (`--bound 1`): status {e['status']}: {e['message']}")
    s = load(after, "fallback-sweep")
    row = s["rows"][0]
    print(f"- `fallback-sweep`: {s['cells_verified']} of {s['cells_run']} verified; "
          f"the row's `lattice_fallbacks` lists bound {row['lattice_fallbacks'][0]['bound']}.")


def replay(replayed, item29):
    keys = [
        ("instance", "planted_k"), ("group", "order"), ("group", "n"),
        ("index_calculus", "recovered"), ("index_calculus", "group_ops"),
        ("index_calculus", "order_phase_mulmods"), ("field_ops", "index_calculus", "mul"),
        ("group", "order_phase", "group_ops"), ("group", "order_phase", "mulmods", "total"),
        ("plan", "bound"), ("group_ops_total",),
    ]

    def get(r, path):
        for k in path:
            if not isinstance(r, dict):
                return None
            r = r.get(k)
        return r

    a, b = summary(item29), summary(replayed)
    same = differ = 0
    for name in a:
        ra, rb = load(item29, name), load(replayed, name)
        for path in keys:
            if get(ra, path) == get(rb, path):
                same += 1
            else:
                differ += 1
                print(f"- DIFF {name} {'.'.join(path)}: {get(ra, path)} → {get(rb, path)}")
    codes = sorted({c for c, _, _ in b.values()})
    print(f"Item-29 replay: {len(b)} commands (exit codes {codes}); {same} values equal to the "
          f"item-29 after arm, {differ} differ, over {', '.join('.'.join(p) for p in keys)}.")
    tot_a = sum(load(item29, n)["seconds_total"] for n in a)
    tot_b = sum(load(replayed, n)["seconds_total"] for n in b)
    print(f"Sum of seconds_total: {tot_a:.1f} (item 29) and {tot_b:.1f} (replay).")


def restart(before, after):
    print("| run | before: exit, status | after: exit, status | p | N bits | planted k | same instance |")
    print("|:--|:--|:--|--:|--:|:--|:--|")
    sb, sa = summary(before), summary(after)
    for name, (code_a, _, _) in sa.items():
        code_b = sb[name][0]
        a, b = load(after, name), load(before, name)

        def st(r, code):
            if r.get("status") == "complete":
                ok = (r.get("index_calculus") or {}).get("matches_planted")
                ok = ok if ok is not None else (r.get("rho") or {}).get("matches_planted")
                return f"{code}, complete" + ("" if ok else " (NOT VERIFIED)")
            return f"{code}, {r.get('status')}: {str(r.get('message', ''))[:60]}"

        same = (a.get("instance", {}).get("planted_k") == b.get("instance", {}).get("planted_k")
                and (a.get("shape") or {}).get("p") == (b.get("shape") or {}).get("p")
                and b.get("status") == "complete")
        print(f"| `{name}` | {st(b, code_b)} | {st(a, code_a)} | {(a.get('shape') or {}).get('p')} "
              f"| {(a.get('group') or {}).get('n_bits')} | {(a.get('instance') or {}).get('planted_k')} "
              f"| {'yes' if same else 'no'} |")


def inspect_table(before, after):
    print("| curve | order source (run) | run: bound (source) | inspect before: walk / lines | "
          "inspect after: walk / lines | agrees after | lattice plan after |")
    print("|:--|:--|:--|:--|:--|:--|:--|")
    names = [n[: -len("-run")] for n in summary(after) if n.endswith("-run")]
    for name in names:
        r = load(after, f"{name}-run")
        ib, ia = load(before, f"{name}-inspect"), load(after, f"{name}-inspect")
        plan = r.get("plan") or {}
        auto = plan.get("automatic_bound", plan.get("bound"))
        src = (r.get("group") or {}).get("order_source") or ""
        src = "lattice" if src.startswith("relation lattice") else src.split(" ")[0]
        rs = plan.get("relation_source")
        chosen = ia["bound_lines"] if rs == "lines" else ia["bound_walk"]
        lat = ia.get("plan_lattice")
        print(f"| `{name}` | {src} | {plan.get('bound')} ({plan.get('bound_source')}"
              f"{', automatic ' + str(plan.get('automatic_bound')) if 'automatic_bound' in plan else ''}; {rs}) "
              f"| {ib['bound_walk']} / {ib['bound_lines']} | {ia['bound_walk']} / {ia['bound_lines']} "
              f"| {'yes' if chosen == auto else 'NO'} "
              f"| {'places by degree ' + str(lat['places_by_degree']) if lat else '—'} |")


def main():
    before, after, replayed, item29 = sys.argv[1:5]
    print("## Default sweep, before and after\n")
    default_check(before, after)
    print("\n## Sweeps with the run options\n")
    names = [n for n in summary(after) if n not in ("default",) and not n.startswith("fallback")]
    sweep_table(after, names)
    print("\n## The lattice fallback\n")
    fallback(after)
    print("\n## Item-29 commands on the new binary\n")
    replay(replayed, item29)
    if len(sys.argv) > 6:
        print("\n## The restarted Jacobi-sum search\n")
        restart(sys.argv[5], sys.argv[6])
    if len(sys.argv) > 8:
        print("\n## `inspect` against `run`\n")
        inspect_table(sys.argv[7], sys.argv[8])


if __name__ == "__main__":
    main()
