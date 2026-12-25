#!/usr/bin/env python3
"""Round-3 verification of RSAORC RESULTS.md (item 6).  local development check, not a benchmark record,
[pcc:unverified].  Analysis only: no server, no timed run, no random draw (see seeds.json).
Writes check_round3.json and prints a log.  Does not write outside this directory."""
import json, os, re, sys, time, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import indep

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
SCR = "/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad"
out = {"label": "local development check, not a benchmark record, [pcc:unverified]"}
t0w, t0c = time.time(), time.process_time()
out["loadavg_start"] = open("/proc/loadavg").read().strip()
fails = []
def chk(name, ok, detail=""):
    out.setdefault("checks", []).append({"name": name, "ok": bool(ok), "detail": detail})
    print(("OK   " if ok else "FAIL ") + name + (" :: " + str(detail) if detail else ""))
    if not ok: fails.append(name)

v1 = json.load(open(f"{LANE}/results.json"))
rep = json.load(open(f"{LANE}/repair/results.json"))
md = open(f"{LANE}/RESULTS.md").read()

# ---------------- (a) drift sentence ----------------
m = re.search(r"log10 p between (-?[\d.]+) and (-?[\d.]+) at n = 10\^4 and between (-?[\d.]+) and (-?[\d.]+) at n = 10\^5 across both OpenSSL servers \(A and B\)", md)
chk("a0 sentence parses", m is not None)
sent = tuple(float(g) for g in m.groups())
out["sentence_numbers"] = sent
# a1: stored analyses, correct arm, both servers
rng = {}
for st in ("n1", "n2"):
    vals = [(x["log10_p"], r["raw_file"], sv, x["cell"]) for r in v1["runs"] if r["arm"] == "correct" and r["stage"] == st
            for sv, s in r["analysis"]["servers"].items() if sv in ("A", "B") for x in s["drift_first_vs_second_half"]]
    rng[st] = {"max": max(v[0] for v in vals), "min": min(v[0] for v in vals), "count": len(vals),
               "argmax": max(vals)[1:], "argmin": min(vals)[1:]}
out["a1_from_results_json"] = rng
chk("a1 n=1e4 range from results.json equals sentence (round to 1 dp)", (round(rng["n1"]["max"], 1), round(rng["n1"]["min"], 1)) == sent[:2], rng["n1"])
chk("a1 n=1e5 range from results.json equals sentence (round to 1 dp)", (round(rng["n2"]["max"], 1), round(rng["n2"]["min"], 1)) == sent[2:], rng["n2"])
# which servers contribute, per-server ranges at n2
per_srv = {}
for r in v1["runs"]:
    if r["arm"] == "correct" and r["stage"] == "n2":
        for sv, s in r["analysis"]["servers"].items():
            v = [x["log10_p"] for x in s["drift_first_vs_second_half"]]
            per_srv[sv] = (round(max(v), 1), round(min(v), 1))
out["a1_n2_per_server"] = per_srv
print("   n2 per-server drift log10p (max,min):", per_srv)
chk("a1 n=1e5 per-server ranges span the sentence range", per_srv["A"][1] == -100.0 or per_srv["B"][1] == -138.4)
# does the range of the sentence include every other arm's n=1e5 drift? (the sentence says OpenSSL server only)
others = {}
for r in v1["runs"]:
    if r["stage"] == "n2" and r["arm"] != "correct":
        v = [x["log10_p"] for s in r["analysis"]["servers"].values() for x in s["drift_first_vs_second_half"]]
        others[r["arm"]] = (round(max(v), 1), round(min(v), 1))
out["a1_other_arms_n2_v1_planted_superseded"] = others
print("   other (superseded planted) n2 arms drift:", others)

# a2: independent recomputation from raw files (first half vs second half, n//2 split)
rawdir = f"{LANE}/raw"
raw_ok = True
rawrng = {"n1": [], "n2": []}
maxdiff = 0.0
for r in v1["runs"]:
    if r["arm"] != "correct":
        continue
    p = f"{LANE}/{r['raw_file']}"
    if not os.path.exists(p):
        raw_ok = False; print("   raw missing:", p); continue
    chk(f"a2 sha256 {r['raw_file']}", indep.sha256(p) == r["raw_sha256"])
    raw = indep.load_raw(p)
    half = raw["n"] // 2
    for sv in ("A", "B"):
        for cl in indep.CLASSES:
            i = raw["cells"].index((sv, cl))
            col = raw["t"][:, i]
            x = col[:half][col[:half] >= 0]; y = col[half:][col[half:] >= 0]
            res = indep.mw(x, y)
            rawrng[r["stage"]].append(res["log10_p"])
            st = next(d for d in r["analysis"]["servers"][sv]["drift_first_vs_second_half"] if d["cell"] == f"{sv}/{cl}")
            maxdiff = max(maxdiff, abs(res["log10_p"] - st["log10_p"]) / max(1.0, abs(st["log10_p"])))
out["a2_raw_present"] = raw_ok
if raw_ok:
    rr = {k: (max(v), min(v), len(v)) for k, v in rawrng.items()}
    out["a2_from_raw"] = rr
    out["a2_max_rel_diff_vs_stored_log10p"] = maxdiff
    print("   raw-derived drift ranges:", rr, "max rel diff vs stored", maxdiff)
    chk("a2 raw n=1e4 range equals sentence", (round(rr["n1"][0], 1), round(rr["n1"][1], 1)) == sent[:2], rr["n1"])
    chk("a2 raw n=1e5 range equals sentence", (round(rr["n2"][0], 1), round(rr["n2"][1], 1)) == sent[2:], rr["n2"])
    chk("a2 raw per-cell drift equals stored (rel 1e-6)", maxdiff < 1e-6, maxdiff)

# ---------------- (c) headlines from raw + results.json ----------------
def analyse_planted(path):
    raw = indep.load_raw(path)
    n = raw["n"]
    idx = {c: raw["cells"].index(("planted", c)) for c in indep.CLASSES}
    pairs, diffs, same = [], [], []
    import itertools
    for a, b in itertools.combinations(indep.CLASSES, 2):
        res = indep.mw(raw["t"][:, idx[a]], raw["t"][:, idx[b]])
        padj = res["log10_p"] + math.log10(21)     # Bonferroni over the 21 within-server pairs
        flagged = padj < -3.0                      # adjusted p < 0.001
        exp_differ = (a in indep.DELAYED) != (b in indep.DELAYED)
        (diffs if exp_differ else same).append((flagged, abs(res["z"]), res["median_diff"], a, b))
    shifts = []
    for d in indep.DELAYED:
        for v in indep.CLASSES:
            if v not in indep.DELAYED:
                shifts.append(float(np.median(raw["t"][:, idx[d]]) - np.median(raw["t"][:, idx[v]])))
    return {"n": n, "differ_flagged": sum(f for f, *_ in diffs), "differ_pairs": len(diffs),
            "same_flagged": sum(f for f, *_ in same), "same_pairs": len(same),
            "shift_ns": float(np.mean(shifts)), "mean_abs_z_differ": float(np.mean([z for _, z, *_ in diffs])),
            "max_abs_z_differ": max(z for _, z, *_ in diffs), "max_abs_z_same": max(z for _, z, *_ in same),
            "failures": int((raw["t"] < 0).sum())}

H = {}
for r in rep["runs"]:
    if r["arm"] in ("planted0", "planted1", "planted3") :
        p = f"{LANE}/repair/{r['raw_file']}"      # repair raw_file paths are relative to repair/ (the lane-root raw/ holds the superseded v1 files of the same names)
        if not os.path.exists(p):
            print("   raw missing", p); continue
        chk(f"c sha256 {r['raw_file']}", indep.sha256(p) == r["raw_sha256"])
        a = analyse_planted(p)
        a["stored_differ"] = r["analysis"]["servers"]["planted"]["expected_differ_flagged"]
        a["stored_same"] = r["analysis"]["servers"]["planted"]["expected_same_flagged"]
        H[f"{r['arm']}_{r['stage']}_rep{r['rep']}"] = a
        print("   ", r["arm"], r["stage"], r["rep"], {k: (round(v, 3) if isinstance(v, float) else v) for k, v in a.items()})
out["c_raw"] = H
def get(k): return H[k]
if H:
    # D=0 control
    c1 = [get(f"planted0_n1_rep{i}") for i in range(3)]
    c2 = get("planted0_n2_rep10")
    chk("c D=0 control n=1e5 flagged 0/12 (raw, own MW+Bonferroni)", c2["differ_flagged"] == 0 and c2["differ_pairs"] == 12, c2["stored_differ"])
    chk("c D=0 control n=1e5 equals stored string", f"{c2['differ_flagged']}/{c2['differ_pairs']}" == c2["stored_differ"])
    chk("c D=0 control n=1e4 pooled 0/36", sum(a["differ_flagged"] for a in c1) == 0 and sum(a["differ_pairs"] for a in c1) == 36)
    d1 = get("planted1_n2_rep10")
    chk("c D=1 n=1e5 flagged 12/12", d1["differ_flagged"] == 12 and d1["differ_pairs"] == 12, f"stored {d1['stored_differ']}")
    chk("c D=1 n=1e5 expected-same 0/9", d1["same_flagged"] == 0)
    chk("c D=1 n=1e5 realised shift 0.71 us (raw, rounds to 710 ns)", round(d1["shift_ns"]) == 710, d1["shift_ns"])
    chk("c RESULTS.md text contains 'D = 1 us flagged 12/12 (signed realised shift 710 ns'", "D = 1 us flagged 12/12 (signed realised shift 710 ns" in md)
    chk("c RESULTS.md text contains 'D = 0 control: 0/12 expected-differ pairs flagged'", "D = 0 control: 0/12 expected-differ pairs flagged" in md)
    # n1 resolution 1-3 us
    d1n1 = [get(f"planted1_n1_rep{i}") for i in range(3)]
    d3n1 = get("planted3_n1_rep0")
    chk("c n=1e4 D=1: 0 of 3 replicates flagged, pooled 0/36", all(a["differ_flagged"] == 0 for a in d1n1) and sum(a["differ_pairs"] for a in d1n1) == 36,
        [a["differ_flagged"] for a in d1n1])
    chk("c n=1e4 D=3: flagged 11/12 (one replicate)", d3n1["differ_flagged"] == 11 and d3n1["differ_pairs"] == 12, d3n1["stored_differ"])
    chk("c n=1e4 resolution is between 1 and 3 us (D=1 unflagged, D=3 flagged, D=0 control clean)",
        all(a["differ_flagged"] == 0 for a in d1n1 + c1) and d3n1["differ_flagged"] > 0)
    pooled1 = float(np.mean([a["shift_ns"] for a in d1n1]))
    chk("c n=1e4 D=1 pooled shift 0.64 us (635 ns)", round(pooled1) == 635, pooled1)
    chk("c RESULTS.md text states 'between 1 and 3 us'", "between 1 and 3 us" in md)
    # compare my flags with the stored string everywhere checked
    allmatch = all(f"{a['differ_flagged']}/{a['differ_pairs']}" == a["stored_differ"] and f"{a['same_flagged']}/{a['same_pairs']}" == a["stored_same"] for a in H.values())
    chk("c every checked run: own flagged counts equal stored strings", allmatch)

# ---------------- (d) lane-root results.json labels ----------------
d = {}
d["H1"] = v1.get("H1"); d["H2"] = v1.get("H2"); d["H3"] = v1.get("H3"); d["repair_note"] = v1.get("repair_note")
out["d_lane_root_labels"] = d
print("   H2:", json.dumps(v1["H2"])[:600]); print("   H3:", json.dumps(v1["H3"])[:900]); print("   repair_note:", v1.get("repair_note"))
out["d_H2_outcome"] = v1["H2"].get("outcome") if isinstance(v1["H2"], dict) else v1["H2"]
out["d_h3_text_resolution_le_1us"] = "<= 1 us" in json.dumps(v1["H3"])
# also the repair results.json (is its H2/H3 correct?)
out["d_repair_H2"] = rep.get("H2"); out["d_repair_H3_keys"] = list(rep["H3"].keys()) if isinstance(rep.get("H3"), dict) else rep.get("H3")
print("   repair H2:", json.dumps(rep.get("H2"))[:500])

out["wall_s"] = time.time() - t0w; out["cpu_s"] = time.process_time() - t0c
out["loadavg_end"] = open("/proc/loadavg").read().strip()
out["failed_checks"] = fails
json.dump(out, open(os.path.join(HERE, "check_round3.json"), "w"), indent=1, default=str)
print("wall %.1f s cpu %.1f s loadavg start %s end %s" % (out["wall_s"], out["cpu_s"], out["loadavg_start"], out["loadavg_end"]))
print("FAILED:", fails)
sys.exit(1 if fails else 0)
