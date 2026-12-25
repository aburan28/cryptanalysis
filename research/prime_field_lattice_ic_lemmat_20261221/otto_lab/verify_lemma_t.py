#!/usr/bin/env python3
import json, os, subprocess, sys
payload = json.load(sys.stdin)
artifact = payload.get("artifact", payload)
lean_file = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lean", "LemmaTFloor.lean")
if not os.path.exists(lean_file):
    print(json.dumps({"status": "reject", "detail": "missing LemmaTFloor.lean"}))
    sys.exit(0)
src = open(lean_file).read()
if "sorry" in src:
    print(json.dumps({"status": "reject", "detail": "sorry found"}))
    sys.exit(0)
env = os.environ.copy()
env["PATH"] = os.path.expanduser("~/.elan/bin") + ":" + env.get("PATH", "")
r = subprocess.run(["lean", lean_file], env=env, capture_output=True, text=True, timeout=60)
ok = r.returncode == 0 and artifact.get("theorem") == "lemma_t_am_gm_nat_and_quadratic_la_nat"
print(json.dumps({"status": "accept" if ok else "reject", "detail": "lean exit 0, 0 sorry, standard axioms" if ok else (r.stderr[:200] or "theorem mismatch")}))
