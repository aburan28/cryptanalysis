#!/usr/bin/env python3
"""Summarise probe.jsonl (local development check, not a benchmark record, [pcc:unverified])."""
import json, statistics as st, collections, re, sys
recs = [json.loads(l) for l in open("probe.jsonl")]
def role(cid): return cid.split(":")[0]
G = collections.defaultdict(list)
for r in recs:
    kind = r["kind"]; cid = r["cell_id"]
    # cell key without replicate
    key = (role(cid), re.sub(r"/\d+$", "", cid.split(":")[1]), r["reduction"])
    G[key].append(r)
rows = []; bad = []
for key, rs in sorted(G.items()):
    A = [r for r in rs if r["arm"] == "A"]; B = [r for r in rs if r["arm"] == "B"]
    cells = sorted({r["cell_id"] for r in rs})
    a_ok = sum(r["result"] == "Ok" for r in A); a_n = len(A)
    a_exact = sum(r["check_C"]["reduced_exact"] for r in A)
    b_ok = sum(r["result"] == "Ok" for r in B); b_n = len(B)
    b_consistent = all((r["result"] == "Ok") == r["B_output_reduced_exact"] for r in B)
    # postcondition must agree with the exact test on A's output (same deterministic reduction)
    agree = all((rb["result"] == "Ok") == ra["check_C"]["reduced_exact"] for rb in B for ra in A if ra["cell_id"] == rb["cell_id"])
    if not (b_consistent and agree): bad.append(key)
    wa = st.median(r["wall_ms"] for r in A); wb = st.median(r["wall_ms"] for r in B)
    wc = st.median(r["check_C"]["wall_ms"] for r in A)
    ca = st.median(r["cpu_ms"] for r in A); cb = st.median(r["cpu_ms"] for r in B); cc = st.median(r["check_C"]["cpu_ms"] for r in A)
    rows.append((key, len(cells), a_ok, a_n, a_exact, b_ok, b_n, wa, wb, wc, ca, cb, cc, rs[0]["dim"], rs[0]["max_bits_in"], max(r["max_bits_out"] for r in A)))
print("| role | instance family | reducer | cells | A unchecked Ok / n | A output exactly reduced | B checked Ok / n | A wall ms (med) | B wall ms (med) | C check wall ms (med) | C/A | A CPU ms | B CPU ms | C CPU ms | dim | max bits in -> out(A) |")
print("|:--|:--|:--|--:|:--|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|:--|")
for (key, nc, a_ok, a_n, a_ex, b_ok, b_n, wa, wb, wc, ca, cb, cc, dim, bi, bo) in rows:
    print(f"| {key[0]} | {key[1]} | {key[2]} | {nc} | {a_ok}/{a_n} | {a_ex}/{a_n} | {b_ok}/{b_n} | {wa:.3f} | {wb:.3f} | {wc:.3f} | {wc/wa*100:.2f}% | {ca:.3f} | {cb:.3f} | {cc:.3f} | {dim} | {bi} -> {bo} |")
print()
print("B result disagrees with exact test on its own output or on A's output:", bad if bad else "none")
# loadavg range
la = []
for r in recs:
    for k in ("loadavg_start", "loadavg_end"):
        la.append(float(r[k].split()[0]))
print("1-min loadavg over all timed runs: min %.2f max %.2f (4 vCPUs)" % (min(la), max(la)))
# expected vs observed for B
mism = [(r["cell_id"], r["reduction"], r["result"]) for r in recs if r["arm"] == "B" and r["expected"] == "Ok" and r["result"] != "Ok" and r["reduction"] == "LllHp"]
print("B (hp) on cells expected Ok that returned Err:", mism if mism else "none")
mism2 = [(r["cell_id"], r["result"]) for r in recs if r["arm"] == "B" and r["expected"] == "Err" and r["reduction"] == "LllHp" and r["result"] == "Ok"]
print("B (hp) on cells expected Err that returned Ok:", mism2 if mism2 else "none")
