#!/usr/bin/env python3
"""The n = 2 superelliptic shapes (y^(2g+1) = x^2 + b x + c, the default
shape at genus 2, 5, 8, 11, 17, 23 and 29) before and after they ran on the
hyperelliptic engine: `hec run --model superelliptic --genus g`, default
options (the default source: Jacobi sums up to genus 8, a random curve over
a small field beyond), seed 1, one run after another with a time limit.
The binary before runs genus 2, 5 and 8 (genus 11 ran for 75 minutes in
the matrix without finishing). Single runs on a shared container, not
benchmark records. [pcc:unverified]
Usage: route.py <before binary> <after binary> [limit seconds]; writes
route.json and route.md next to the script, the reports in route/."""
import json, os, subprocess, sys, time

here = os.path.dirname(os.path.abspath(__file__))
before, after = sys.argv[1], sys.argv[2]
limit = float(sys.argv[3]) if len(sys.argv) > 3 else 1800
os.makedirs(os.path.join(here, "route"), exist_ok=True)
rows = []
cells = [("before", before, g) for g in (2, 5, 8)] + \
        [("after", after, g) for g in (2, 5, 8, 11, 17, 23, 29)]
for arm, binary, g in cells:
    args = [binary, "hec", "run", "--model", "superelliptic", "--genus", str(g), "--seed", "1", "--json"]
    t0 = time.time()
    try:
        o = subprocess.run(args, capture_output=True, text=True, timeout=limit)
        code, out = o.returncode, o.stdout
    except subprocess.TimeoutExpired as e:
        code, out = "timeout", (e.stdout or b"").decode() if isinstance(e.stdout, bytes) else (e.stdout or "")
    wall = time.time() - t0
    open(os.path.join(here, "route", f"{arm}-g{g}.json"), "w").write(out or "")
    try:
        v = json.loads(out)
    except Exception:
        v = {}
    sh, ic, fo = v.get("shape") or {}, v.get("index_calculus") or {}, v.get("field_ops") or {}
    rec = {"arm": arm, "genus": g, "exit": code, "wall_seconds": round(wall, 2),
           "status": v.get("status"), "error": (v.get("error") or "")[:300],
           "curve": (sh.get("curve") or "")[:200], "engine": sh.get("engine"),
           "m": sh.get("m"), "deg_f": sh.get("deg_f"), "p": sh.get("p"), "source": sh.get("source"),
           "order_source": ((v.get("group") or {}).get("order_source") or "")[:60],
           "n_bits": (v.get("instance") or {}).get("n_bits"),
           "verified": ic.get("verified"), "matches_planted": ic.get("matches_planted"),
           "seconds_total": v.get("seconds_total"),
           "c_j_add_mul": (fo.get("c_j") or {}).get("add_mul")}
    rows.append(rec)
    print(f"{arm:6} g={g:2} exit={code} {wall:8.2f}s status={rec['status']} verified={rec['verified']} "
          f"c_J={rec['c_j_add_mul']} {rec['error'][:100]}", flush=True)
json.dump(rows, open(os.path.join(here, "route.json"), "w"), indent=1)
with open(os.path.join(here, "route.md"), "w") as md:
    md.write("| arm | g | curve | engine | exit | status | verified | wall s | c_J (products per addition) |\n")
    md.write("|:--|--:|:--|:--|:--|:--|:--|--:|--:|\n")
    for r in rows:
        cj = r["c_j_add_mul"]
        md.write(f"| {r['arm']} | {r['genus']} | {r['curve'].split(' [')[0]} | "
                 f"{'hyperelliptic' if r['engine'] else 'ideal'} | {r['exit']} | {r['status'] or ''} | "
                 f"{r['verified']} | {r['wall_seconds']:.2f} | {'' if cj is None else f'{cj:.0f}'} |\n")
    for r in rows:
        if r["error"]:
            md.write(f"\n- {r['arm']} genus {r['genus']}: {r['error']}\n")
print(open(os.path.join(here, "route.md")).read())
