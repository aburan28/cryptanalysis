#!/usr/bin/env python3
"""The `ic hec` functional matrix (matrix.sh) as a table: every cell of every
sweep, verified, skipped (with its reason) or failed, with its wall time,
the run's own time and what the run left out (preparation, refused draws).
Where the run before item 31 has the same cell, its wall time too, and
with --previous the wall time of the same cell in an earlier matrix (a
sweep there may have been split by a restart: trigonal-29-32 is matched by
model and genus). A sweep stopped by its time limit has no JSON; its
finished cells are read from the .stderr lines. Superelliptic cells with
m = 2g + 1 (the n = 2 shapes) are marked "hyperelliptic engine" in odd
characteristic. [pcc:unverified]
Usage: matrix_table.py <out dir> [<before out dir>] [--previous <dir>];
writes matrix.md and matrix.json next to the script."""
import json, os, re, sys

argv = sys.argv[1:]
previous = None
if "--previous" in argv:
    i = argv.index("--previous")
    previous = argv[i + 1]
    del argv[i:i + 2]
out = argv[0]
before = argv[1] if len(argv) > 1 else None
here = os.path.dirname(os.path.abspath(__file__))

line = re.compile(
    r"^\s+(\S+)\s+g=(\d+)\s+(?:p=(\d+) N=(\d+) bits.*?verified=(\w+) \(([0-9.]+)s\)|skipped: (.*)|failed: (.*))$"
)


# The commands of matrix.sh, for sweeps whose summary line has none.
commands = {}
for ln in open(os.path.join(here, "matrix.sh")):
    m = re.match(r"^\s+run (\S+) (sweep .*)$", ln)
    if m:
        commands[m.group(1)] = m.group(2)


def sweeps(d):
    """name -> (exit code, wall seconds, args) from summary.tsv. A sweep a
    container restart killed has the code "killed", no seconds, and a
    later line for the genera it had not reached (matrix_resume.sh)."""
    res = {}
    for ln in open(os.path.join(d, "summary.tsv")):
        name, code, sec, args = ln.rstrip("\n").split("\t", 3)
        if code == "killed" and name in commands:
            args = commands[name] + " " + args
        res[name] = (int(code) if code.lstrip("-").isdigit() else code,
                     float(sec) if sec else None, args)
    return res


def cells(d, name):
    """The cells of one sweep: from its JSON, else from its stderr."""
    try:
        v = json.load(open(os.path.join(d, f"{name}.json")))
        return v["rows"], True
    except Exception:
        pass
    rows = []
    for ln in open(os.path.join(d, f"{name}.stderr")):
        m = line.match(ln.rstrip("\n"))
        if not m:
            continue
        model, g, p, n, ver, sec, skip, fail = m.groups()
        if skip is not None:
            rows.append({"model": model, "genus": int(g), "status": "skipped", "reason": skip})
        elif fail is not None:
            rows.append({"model": model, "genus": int(g), "status": "failed", "reason": fail})
        else:
            rows.append({"model": model, "genus": int(g), "p": int(p), "n_bits": int(n),
                         "status": "complete" if ver == "true" else "failed",
                         "ic_verified": ver == "true", "seconds": float(sec),
                         "from_stderr": True})
    return rows, False


def key(name, r):
    return (name, r["model"], r["genus"])


after_sw = sweeps(out)
before_sw = sweeps(before) if before else {}
before_rows = {}
for name in before_sw:
    rows, _ = cells(before, name)
    for r in rows:
        before_rows[key(name, r)] = r

family = lambda name: re.sub(r"-\d+-\d+$", "", name)
previous_rows = {}
if previous:
    for name in sweeps(previous):
        rows, _ = cells(previous, name)
        for r in rows:
            previous_rows[(family(name), r["model"], r["genus"])] = r


def routed(r):
    return (r["model"] == "superelliptic" and r.get("m") == 2 * r["genus"] + 1
            and (r.get("p") or 3) % 2 == 1)


table = []
for name, (code, wall, args) in after_sw.items():
    rows, whole = cells(out, name)
    for r in rows:
        b = before_rows.get(key(name, r))
        pr = previous_rows.get((family(name), r["model"], r["genus"]))
        table.append({
            "sweep": name, "sweep_exit": code, "model": r["model"], "genus": r["genus"],
            "m": r.get("m"), "p": r.get("p"), "seed": r.get("seed"),
            "status": r.get("status"),
            "verified": r.get("ic_verified") if r.get("status") == "complete" else None,
            "rho_verified": r.get("rho_verified"),
            "reason": r.get("reason"), "n_bits": r.get("n_bits"),
            "order_source": (r.get("order_source") or "")[:24] or None,
            "seconds": r.get("seconds"), "seconds_total": r.get("seconds_total"),
            "seconds_prepare": r.get("seconds_prepare"),
            "discarded_draws": r.get("discarded_draws"),
            "curve_draws": r.get("curve_draws"),
            "before_seconds": b.get("seconds") if b else None,
            "before_p": b.get("p") if b else None,
            "before_seed": b.get("seed") if b else None,
            "previous_status": pr.get("status") if pr else None,
            "previous_seconds": pr.get("seconds") if pr else None,
            "hyperelliptic_engine": routed(r) if r.get("status") == "complete" else None,
            "from_stderr": not whole,
        })
json.dump(table, open(os.path.join(here, "matrix.json"), "w"), indent=1)

md = open(os.path.join(here, "matrix.md"), "w")


def out_(s=""):
    print(s)
    md.write(s + "\n")


out_("| sweep: command | exit | wall s | cells | verified | skipped | failed |")
out_("|:--|--:|--:|--:|--:|--:|--:|")
for name, (code, wall, args) in after_sw.items():
    rs = [t for t in table if t["sweep"] == name]
    out_(f"| {name}: `{args}` | {code} | {'' if wall is None else f'{wall:.1f}'} | {len(rs)} | "
         f"{sum(1 for t in rs if t['status'] == 'complete' and t['verified'])} | "
         f"{sum(1 for t in rs if t['status'] == 'skipped')} | "
         f"{sum(1 for t in rs if t['status'] == 'failed' or (t['status'] == 'complete' and not t['verified']))} |")
out_()
out_("Skipped cells:")
out_()
for t in table:
    if t["status"] == "skipped":
        out_(f"- {t['sweep']} genus {t['genus']}: {t['reason']}")
out_()
out_("Every cell (wall `s` is the cell's; `run` is `seconds_total`; `prep` is "
     "`seconds_prepare`; `drawn` is the refused draws; `before` is the same "
     "cell on the binary before item 31, where it ran" +
     ("; `previous` is the same cell in the earlier matrix, `ref` meaning "
      "it was refused there" if previous else "") +
     "; `†` marks a superelliptic `n = 2` cell on the hyperelliptic engine):")
out_()
out_("| sweep | g | m | p | seed | N bits | status | s | run | prep | drawn | before s |"
     + (" previous s |" if previous else ""))
out_("|:--|--:|--:|--:|--:|--:|:--|--:|--:|--:|--:|--:|" + ("--:|" if previous else ""))
f = lambda x, d=1: "" if x is None else (f"{x:.{d}f}" if isinstance(x, float) else str(x))
for t in table:
    st = t["status"] if t["status"] != "complete" else ("verified" if t["verified"] else "NOT verified")
    if t["from_stderr"]:
        st += " (stderr)"
    if t["hyperelliptic_engine"]:
        st += " †"
    prev = ""
    if previous:
        prev = (" ref |" if t["previous_status"] == "skipped" and t["status"] != "skipped"
                else f" {f(t['previous_seconds'])} |")
    out_(f"| {t['sweep']} | {t['genus']} | {f(t['m'])} | {f(t['p'])} | {f(t['seed'])} | "
         f"{f(t['n_bits'])} | {st} | {f(t['seconds'])} | {f(t['seconds_total'])} | "
         f"{f(t['seconds_prepare'])} | {f(t['discarded_draws'])} | {f(t['before_seconds'])} |"
         + prev)
