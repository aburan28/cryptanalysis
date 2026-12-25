#!/usr/bin/env python3
"""Plan of every matrix cell (inspect, seed 1, default options) on two binaries
(item 31e: ca-ic-U, ca-ic-V): the automatic bound, the DLP relations, the
predicted seconds and the refusal. A plan, not a run. [pcc:unverified]
Usage: plan_compare.py <bin A> <bin B> <out.json>"""
import json, subprocess, sys
A, B, out = sys.argv[1:4]
cells = [("hyperelliptic", None, g) for g in range(2, 33)]
cells += [(q, None, 3) for q in ("picard", "quartic-y4", "plane-quartic", "c34")]
cells += [("trigonal", None, g) for g in range(2, 33)]
cells += [("superelliptic", m, g) for m in (3, 4, None) for g in range(2, 33)]
cells += [("three-point", None, g) for g in (3, 5)]
def plan(binary, model, m, g):
    args = [binary, "hec", "inspect", "--model", model, "--genus", str(g), "--seed", "1", "--json"]
    if m: args += ["--m", str(m)]
    try:
        o = subprocess.run(args, capture_output=True, text=True, timeout=900)
    except subprocess.TimeoutExpired:
        return {"error": "timeout"}
    try:
        v = json.loads(o.stdout)
    except Exception:
        return {"error": (o.stderr or "").strip().splitlines()[-1][:160] if o.stderr.strip() else f"exit {o.returncode}"}
    p = v.get("ic_prediction") or {}
    b = p.get("bound")
    pl = v.get("plan_lines") or v.get("plan_walk") or []
    cand = next((c for c in pl if c.get("bound") == b), {})
    return {"bound": b, "use_lines": cand.get("use_lines"), "relations": p.get("relations"),
            "predicted_seconds": p.get("predicted_seconds"), "run_refuses": p.get("run_refuses"),
            "relation_trials": p.get("relation_trials"), "walk_trials": p.get("walk_trials"),
            "curve": ((v.get("shape") or {}).get("curve") or "")[:80]}
rows = []
for model, m, g in cells:
    a, b = plan(A, model, m, g), plan(B, model, m, g)
    same = all(a.get(k) == b.get(k) for k in ("bound", "use_lines", "run_refuses", "error", "curve"))
    rows.append({"model": model, "m": m, "genus": g, "a": a, "b": b, "same_plan": same})
    flag = "" if same else "  <-- CHANGED"
    def short(x):
        if "error" in x: return "error: " + x["error"][:70]
        ps = x.get("predicted_seconds")
        return f"B={x['bound']} lines={x['use_lines']} {x['relations']} pred={ps:.0f}s refuse={x['run_refuses']}" if ps is not None else f"B={x['bound']} (no prediction)"
    print(f"{model:14} m={m or '-'} g={g:2}  A: {short(a)} | B: {short(b)}{flag}", flush=True)
json.dump(rows, open(out, "w"), indent=1)
print("changed:", [(r["model"], r["m"], r["genus"]) for r in rows if not r["same_plan"]])
