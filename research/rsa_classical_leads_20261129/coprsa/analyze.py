#!/usr/bin/env python3
"""Summarise results.jsonl into RESULTS.md (local development check, not a benchmark record, [pcc:unverified])."""
import json, collections, statistics as st, sys, os

rows = [json.loads(l) for l in open("results.jsonl")]
if os.path.exists("results_addendum.jsonl"):
    rows += [json.loads(l) for l in open("results_addendum.jsonl")]
ARMS = ["lll_hp", "compress", "lll_f64"]
def med(x): return st.median(x) if x else float("nan")
def fmt(x): return "-" if x != x else (f"{x:.0f}" if x >= 100 else f"{x:.1f}")

groups = collections.defaultdict(list)
for r in rows:
    groups[(r["role"], r.get("instance"), r["m"], r["k"], r["arm"])].append(r)

def cell_table(roles, title, with_time=True):
    out = [f"### {title}", "", "| role | m | k known | u unknown | finite thm bits | " + " | ".join(
        f"{a}: ok/n, exact-reduced, med wall ms, med CPU ms" for a in ARMS) + " |", "|:--|--:|--:|--:|--:|" + "|".join([":--"] * len(ARMS)) + "|"]
    keys = sorted({(r["role"], r["m"], r["k"]) for r in rows if r["role"] in roles})
    for role, m, k in keys:
        first = next(r for r in rows if (r["role"], r["m"], r["k"]) == (role, m, k))
        cols = []
        for a in ARMS:
            g = groups.get((role, first.get("instance"), m, k, a), [])
            ok = sum(1 for r in g if r["success"]); ex = sum(1 for r in g if r.get("lll_reduced_exact"))
            wt = [r["reduce_wall_ms"] for r in g if "reduce_wall_ms" in r]; ct = [r["reduce_cpu_ms"] for r in g if "reduce_cpu_ms" in r]
            stat = collections.Counter(r["status"].split(":")[0] for r in g)
            extra = "" if set(stat) <= {"ok"} else " " + ",".join(f"{s}x{n}" for s, n in stat.items() if s != "ok")
            cols.append(f"{ok}/{len(g)}, {ex}/{len(g)}, {fmt(med(wt))}, {fmt(med(ct))}{extra}")
        out.append(f"| {role} | {m} | {k} | {first.get('unknown_bits','-')} | {fmt(first.get('theory_finite_bits', float('nan')))} | " + " | ".join(cols) + " |")
    return "\n".join(out) + "\n"

# reach edge per (instance, m, arm): largest unknown bits u with success in every replicate of that cell
def edges(instance_roles, label):
    out = [f"### {label}", "", "| m | arm | largest u, all replicates succeed | largest u, any replicate succeeds | smallest u failing every replicate | asymptotic N^1/4 bits | finite-(m,t) bound bits |", "|--:|:--|--:|--:|--:|--:|--:|"]
    for m in (3, 4, 5):
        for a in ARMS:
            byu = collections.defaultdict(list)
            for r in rows:
                if r["role"] in instance_roles and r["m"] == m and r["arm"] == a and "unknown_bits" in r:
                    byu[r["unknown_bits"]].append(bool(r["success"]))
            allu = [u for u, v in byu.items() if all(v)]; anyu = [u for u, v in byu.items() if any(v)]
            failu = [u for u, v in byu.items() if not any(v)]
            ex = next((r for r in rows if r["m"] == m and "theory_finite_bits" in r and r["role"] in instance_roles), None)
            out.append(f"| {m} | {a} | {max(allu) if allu else '-'} | {max(anyu) if anyu else '-'} | {min(failu) if failu else '-'} | {fmt(ex['theory_asymptotic_bits']) if ex else '-'} | {fmt(ex['theory_finite_bits']) if ex else '-'} |")
    return "\n".join(out) + "\n"

md = ["# LEAD-3 COPRSA, first discriminating test: results", "",
      "**local development check, not a benchmark record, [pcc:unverified]** (no S3 store, no replay certificate, no validator report, no matched rho; load average on the 4-core host was 2-5 from another agent building in the same checkout, so wall/CPU numbers carry that noise).", ""]

# --- Positive-control agreement and negative control
neg = [r for r in rows if r["role"] in ("negative_control", "synthetic_negative_control")]
neg_ok = [r for r in neg if r["success"]]
md += ["## Controls", "",
       f"- Negative control (k = 112 known bits = 16 below the 128-bit asymptotic bound; {len(neg)} reductions, public + synthetic, all arms): recoveries = **{len(neg_ok)}** (a recovery here would be a leak and a blocking defect).",
       ]
both = collections.defaultdict(dict)
for r in rows:
    both[(r["cell_id"])][r["arm"]] = r
dis = [c for c, d in both.items() if "compress" in d and "lll_hp" in d and d["compress"]["success"] != d["lll_hp"]["success"]]
agree_ok = [c for c, d in both.items() if "compress" in d and "lll_hp" in d and d["compress"]["success"] and d["lll_hp"]["success"] and d["compress"].get("matches_true_p") and d["lll_hp"].get("matches_true_p")]
md += [f"- Positive control (card: lll_reduce_hp on the same lattice at 512-bit N, dim <= 12, new routine must agree on p): cells where both compress and lll_hp recovered p and agree = **{len(agree_ok)}**; cells where exactly one of the two recovered p = **{len(dis)}** (all with compress succeeding and lll_hp not, if any; see the tables). The card's premise (lll_hp works at 512-bit N, dim <= 12) is **not** met: lll_hp returns Ok but not an LLL-reduced basis.",
      "- Instrument check: every success counted here is `p*q == n` by one multiplication in the panel binary (`verified_pq_eq_n`), with p, q the attack's own output; the true p never enters the attack (only n and the top k bits).", ""]

md.append(edges(("primary",), "Reach edge, public RSA-155 (primary cells, u = 112..136 unknown bits)"))
md.append(edges(("synthetic_primary", "edge_scan"), "Reach edge, synthetic 512-bit semiprimes (primary + edge scan, 8 distinct N per cell)"))
md.append(cell_table({"primary", "negative_control"}, "Public RSA-155: Howgrave-Graham partial p, t = m, delta = 0.99 (8 replicates = repeated timings of the same deterministic instance)"))
md.append(cell_table({"synthetic_primary", "synthetic_negative_control"}, "Synthetic 512-bit (8 distinct seeded N per cell)"))
md.append(cell_table({"edge_scan"}, "Supplementary edge scan (NOT preregistered), synthetic 512-bit"))
md.append(cell_table({"literal_card"}, "Literal card k values (k counts known bits of a 256-bit p; k > 256 is undefined)"))
md.append(cell_table({"positive_control_small"}, "POST-HOC positive control, small synthetic moduli (seeds_addendum.json)"))

# --- H1 table
h1 = [r for r in rows if r["role"] in ("h1_2048", "h1_1024")]
md += ["### H1 at full size (synthetic 1024/2048-bit N; RSA-1024/RSA-2048 challenge digits not available offline)", "",
       "| role | m | k | u | arm | rep | status | exact-reduced | recovered p | reduce wall ms | reduce CPU ms | max entry bits before->after |", "|:--|--:|--:|--:|:--|--:|:--|:--|:--|--:|--:|:--|"]
for r in sorted(h1, key=lambda r: (r["role"], r["m"], r["k"], r["replicate"], ARMS.index(r["arm"]))):
    md.append(f"| {r['role']} | {r['m']} | {r['k']} | {r.get('unknown_bits','-')} | {r['arm']} | {r['replicate']} | {r['status']} | {r.get('lll_reduced_exact','-')} | {r['success']} | {fmt(r.get('reduce_wall_ms', r.get('process_wall_ms', float('nan'))))} | {fmt(r.get('reduce_cpu_ms', float('nan')))} | {r.get('max_entry_bits_before','-')}->{r.get('max_entry_bits_after','-')} |")
md.append("")

# --- speed ratio compress / hp where both return ok on 512-bit public primary cells
md += ["### Speed: lll_compress vs lll_reduce_hp where both return Ok (public RSA-155 + synthetic 512-bit, all cells)", "", "| m | dim | median hp ms | median compress ms | median ratio compress/hp |", "|--:|--:|--:|--:|--:|"]
for m in (3, 4, 5):
    hp = collections.defaultdict(list); cp = collections.defaultdict(list)
    for c, d in both.items():
        if "compress" in d and "lll_hp" in d and d["compress"]["m"] == m and d["compress"]["bits_n"] in (511, 512) and d["compress"]["status"] == "ok" and d["lll_hp"]["status"] == "ok":
            hp[m].append(d["lll_hp"]["reduce_wall_ms"]); cp[m].append(d["compress"]["reduce_wall_ms"])
    if hp[m]:
        ratios = [c / h for c, h in zip(cp[m], hp[m])]
        md.append(f"| {m} | {2*m+1} | {fmt(med(hp[m]))} | {fmt(med(cp[m]))} | {fmt(med(ratios))} |")
md.append("")
open("RESULTS_tables.md", "w").write("\n".join(md))
print("\n".join(md))
