#!/usr/bin/env python3
"""Regenerate RESULTS.md from results.jsonl + side files (local development check, not a benchmark record, [pcc:unverified])."""
import json, math, statistics as st, os
H = os.path.dirname(os.path.abspath(__file__))
rows = [json.loads(l) for l in open(f"{H}/results.jsonl")]
man = json.load(open(f"{H}/seeds.json"))
h3 = json.load(open(f"{H}/../h3_fplll.json"))
diag = {i: json.load(open(f"{H}/hp_diagnostic_{i}.json")) for i in ("rsa155", "syn")}
chk = [json.loads(l) for fn in ("fpylll_check_rsa155.jsonl", "fpylll_check_syn.jsonl") for l in open(f"{H}/{fn}")]
f = lambda x, n=1: "-" if x is None else f"{x:.{n}f}"
sel = lambda inst, arm: [r for r in rows if r["instance"] == inst and r["arm"] == arm]
IN = {"rsa155": "RSA-155 (public)", "syn": "synthetic 512-bit"}
o = ["# COPRSA item 3: Howgrave-Graham partial-p at dim 41 (m = 20, t = m)", "",
     "**local development check, not a benchmark record, [pcc:unverified].** No S3 store, replay certificate, validator report or matched rho. "
     "One instance per instance-arm cell (plus one unplanned repeat of `lll_compress` on RSA-155), no replicates beyond that; host load recorded per run. "
     "Frozen manifest `seeds.json` (sha256 in `seeds.sha256`, policy `isogeny-labs/experiment-seeds/v1`) was written before any reduction. "
     "Binaries and source state: `binary.sha256`. Regenerate this file with `python3 make_results.py`.", ""]
# ---- headline
c1, c2 = sel("rsa155", "lll_compress"), sel("syn", "lll_compress")
fp1, fp2 = sel("rsa155", "fplll_lll_reference"), sel("syn", "fplll_lll_reference")
hp1, hp2 = sel("rsa155", "lll_reduce_hp")[0], sel("syn", "lll_reduce_hp")[0]
fmed1 = st.median([r["reduce_wall_s"] for r in fp1]); fmed2 = st.median([r["reduce_wall_s"] for r in fp2])
o += ["## Outcome", "",
      f"- **`lll_compress` finished well inside the 2 h cap** on both dim-41 lattices: reduce wall {c1[0]['reduce_wall_s']:.0f} s (RSA-155) and {c2[0]['reduce_wall_s']:.0f} s (synthetic), "
      f"output exactly LLL-reduced (Rust `is_lll_reduced`, delta 0.99, and fpylll `LLL.is_reduced`), volume preserved, **p recovered with p*q = N on both**. "
      "The card's decision-rule branch for a timeout (\"correct at toy dimension; fplll/flatter through FFI is the tool\") is therefore **not triggered**; the other branch applies (exponent below).",
      f"- **fplll is still far faster**: LLL.reduction on the identical integer lattice, median {fmed1:.2f} s (RSA-155, n = {len(fp1)}) and {fmed2:.2f} s (synthetic, n = {len(fp2)}); "
      f"`lll_compress` is {c1[0]['reduce_wall_s']/fmed1:.0f}x and {c2[0]['reduce_wall_s']/fmed2:.0f}x slower. This is a ratio to the reference, not a speedup; the card's H3 clause (\"equal or better than fplll at dim >= 80\") is not met at dim 41 by three orders of magnitude.",
      f"- **`lll_reduce_hp` returned `Ok` on both lattices after {hp1['reduce_wall_s']:.0f} s / {hp2['reduce_wall_s']:.0f} s, with output that is not LLL-reduced and no recovery** "
      f"(max entry {hp1['stages']['reduced']['max_entry_bits_after']} / {hp2['stages']['reduced']['max_entry_bits_after']} bits from an input of 10235 / 10214 bits): the silent-`Ok` defect of `problems/lll-reduce-hp-silent-ok.md`, now at dim 41. The red team's extrapolation (about 100 h for compress at dim 41) was wrong by about two orders of magnitude; its direction (compress is very much slower than fplll) was right.", ""]
# ---- frozen params
o += ["## Frozen parameters (seeds.json)", "", "| instance | stream | bits N | bits p | m = t | dim | finite (m,t) bound, unknown bits | N^(1/4) | u = floor(bound) - 2 | known bits k |", "|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|"]
for c in man["cells"]:
    o.append(f"| {IN[c['instance']]} | `{c['stream']}` | {c['bits_n']} | {c['bits_p']} | {c['m']} | {c['dim']} | {c['theory_finite_bits']:.4f} | {c['theory_asymptotic_bits']:.3f} | {c['unknown_bits_u']} | {c['known_bits_k']} |")
o += ["", "Bound: `rsa_attacks::coppersmith_partial_p_reach_bits`, `2*(m*log2 p - 0.5*log2 D - (D-1)/4*log2(4/(4*delta-1)) - log2 N*m(m+1)/(2D))/(D-1)`, `D = m+t+1`, delta = 0.99; re-computed in Python from the same closed form (equal to 1e-12). The same function gives 108.9 / 113.1 / 115.7 at m = 3 / 4 / 5 (`../RESULTS.md`). The attack sees only N and the top k bits of p; the lattice is `coppersmith_partial_p_lattice` (and equals, entry for entry, an independent Python construction, checked before the runs).", ""]
# ---- arms
o += ["## Arms (hard cap 7200 s wall: `timeout -s TERM -k 60 7200` on a child process)", "",
      "`reduce wall/CPU` are in-process around the reducer only. `process wall` is the driver's wall (2 s poll granularity, includes construction, lattice export, the exactness certificate and root search); `process CPU` and `max RSS` are `wait4` rusage of the capped child. `loadavg` = /proc/loadavg 1/5/15 min at process start and end; the host is a shared 4-vCPU VM, up to 3 of our processes ran at once (see Run plan).", "",
      "| instance | arm | rep | status | reduce wall s | reduce CPU s | process wall s | process CPU s | max RSS MB | exactly reduced | p recovered (p*q = N) | loadavg start | loadavg end |", "|:--|:--|:--|:--|--:|--:|--:|--:|--:|:--|:--|:--|:--|"]
for r in rows:
    ex = r["lll_reduced_exact"] if r["lll_reduced_exact"] is not None else r.get("lll_reduced_exact_fplll_is_reduced")
    rec = r["p_recovered_pq_eq_n"] if r["p_recovered_pq_eq_n"] is not None else ("n/a; first vector vanishes at true x0: %s" % r.get("first_vector_vanishes_at_true_x0") if r["arm"].startswith("fplll") else None)
    o.append(f"| {IN[r['instance']]} | {r['arm']} | {r.get('rep','r1')} | {r['status']}{' ('+str(r['reduce_status'])+')' if r['status']=='ok' and r['reduce_status'] not in (None,'ok') else ''} | {f(r['reduce_wall_s'],2 if r['arm'].startswith('fplll') else 1)} | {f(r['reduce_cpu_s'],2 if r['arm'].startswith('fplll') else 1)} | {f(r['wall_s'])} | {f(r['cpu_total_s'])} | {r['max_rss_kb']/1024:.0f} | {ex} | {rec} | {r['loadavg_start'].split(' ')[0]} {r['loadavg_start'].split(' ')[1]} | {r['loadavg_end'].split(' ')[0]} {r['loadavg_end'].split(' ')[1]} |")
o += ["", "Exactly-reduced for the fplll rows is fpylll's `LLL.is_reduced(delta=0.99)` (see the caveat below on that checker); for the Rust rows it is `lattice::is_lll_reduced` (exact integer Gram-Schmidt, delta 0.99).", ""]
# ---- ratio table
o += ["## One table: arm, exact output, recovery, wall, ratio to fplll (dim 41, first run of each arm)", "", "| instance | arm | output exactly reduced | p recovered | reduce wall s | ratio to fplll median |", "|:--|:--|:--|:--|--:|--:|"]
for inst, fm in (("rsa155", fmed1), ("syn", fmed2)):
    o.append(f"| {IN[inst]} | fplll LLL (reference) | True | known-answer check only | {fm:.2f} | 1 |")
    for arm in ("lll_compress", "lll_reduce_hp"):
        r = sel(inst, arm)[0]
        o.append(f"| {IN[inst]} | {arm} | {r['lll_reduced_exact']}{' (output invalid)' if not r['lll_reduced_exact'] else ''} | {r['p_recovered_pq_eq_n']} | {r['reduce_wall_s']:.0f} | {r['reduce_wall_s']/fm:.0f}{'' if r['lll_reduced_exact'] else ' (prices a wrong answer)'} |")
o.append("")
# ---- repeat
if len(c1) > 1:
    w = [r["reduce_wall_s"] for r in c1]; cp = [r["reduce_cpu_s"] for r in c1]
    o += ["## Repeat of lll_compress on RSA-155 (timing noise, not preregistered)", "",
          f"Two runs: reduce wall {w[0]:.1f} s and {w[1]:.1f} s (CPU {cp[0]:.1f} s and {cp[1]:.1f} s); difference {abs(w[0]-w[1])/min(w):.1%}. Reduced-basis sha256 of the two runs equal: {[json.loads(l) for l in open(H+'/work/rsa155_lll_compress.stdout') if 'certified' in l][0]['reduced_sha256'] == [json.loads(l) for l in open(H+'/work/rsa155_lll_compress_rep2.stdout') if 'certified' in l][0]['reduced_sha256']}. "
          f"Load during run 1: {c1[0]['loadavg_start'].split(' 1/')[0]} to {c1[0]['loadavg_end'].split(' 1/')[0]}; run 2: {c1[1]['loadavg_start'].split(' 1/')[0]} to {c1[1]['loadavg_end'].split(' 1/')[0]}.", ""]
# ---- exponent
o += ["## Decision rule: implied exponent against the dim 7-21 points of ../h3_fplll.json", "",
      "Points are medians of `compress_runner` wall (5 runs each, a different lattice family: 512-bit N, u = 112 for m = 3, 4, 5 and u = 100 for the synthetic m = 10 point, so entry size grows with dim in the same way as here, 1536 to 5110 bits against 10235 bits at dim 41). Implied e = ln(w41 / w_d) / ln(41 / d), using the first-run reduce wall of the RSA-155 / synthetic dim-41 cell.", "",
      "| from point | dim | wall s | e to RSA-155 dim 41 | e to synthetic dim 41 |", "|:--|--:|--:|--:|--:|"]
pts = [(r["case"], r["dim"], st.median([x[0] for x in r["compress"]])) for r in h3 if r["case"].startswith("RSA-155") or r["case"].startswith("synthetic 512")]
for name, d, t in pts:
    o.append(f"| {name} | {d} | {t:.4f} | {math.log(c1[0]['reduce_wall_s']/t)/math.log(41/d):.2f} | {math.log(c2[0]['reduce_wall_s']/t)/math.log(41/d):.2f} |")
o += ["", f"Between the last measured point (dim 21, {pts[-1][2]:.1f} s) and dim 41 the local exponent is {math.log(c1[0]['reduce_wall_s']/pts[-1][2])/math.log(41/21):.2f} (RSA-155) / {math.log(c2[0]['reduce_wall_s']/pts[-1][2])/math.log(41/21):.2f} (synthetic); the dim 7-21 fit the red team made (about 7.2) overstated it. One lattice per cell, so this is a two-point slope, not a fitted exponent with an interval. Extrapolating it to dim 81 (two points beyond the data, labelled as such): 3470 s x (81/41)^5.4 is about 38 h; not measured.", ""]
# ---- hp diagnostics
o += ["## Why the lll_reduce_hp output cannot be reduced, and a checker caveat", "",
      "The lattice is triangular, so log2 det = m(m+1)/2 log2 N + (sum_{k=0..2m} k) u is exact. A delta = 0.99, size-reduced basis has |b*_{i+1}|^2 >= 0.74 |b*_i|^2, so sum_i log2 |b*_i| >= 41 log2|b_1| - 0.2158 * 820. `hp_diagnostic.py` evaluates this from the first-vector size:", "",
      "| instance | arm | log2 |b_1| | max log2 row norm | sum log2 row norms | exact log2 det | minimum possible sum if reduced | reduced possible by volume? |", "|:--|:--|--:|--:|--:|--:|--:|:--|"]
for inst in ("rsa155", "syn"):
    for arm in ("compress", "fplll", "hp"):
        d = diag[inst][arm]
        o.append(f"| {IN[inst]} | {arm} | {d['log2_norm_b1']:.1f} | {d['log2_norm_rows_max']:.1f} | {d['sum_log2_row_norms']:.0f} | {diag[inst]['log2_det_exact_triangular']:.0f} | {d['min_possible_log2_det_if_delta0_99_reduced_from_b1']:.0f} | {d['delta_reduced_possible_by_volume']} |")
o += ["", "For both hp outputs the volume argument rules out reducedness by itself (the minimum possible sum exceeds log2 det), independent of any Gram-Schmidt code, agreeing with the Rust exact check (`false`). **Caveat: fpylll 0.6.4 `LLL.is_reduced(delta=0.99)` returned `True` on both hp outputs (120603 / 121215-bit entries)**, a false positive by that argument (fplll's default floating-point Gram-Schmidt is not trustworthy at that entry size); the exact Rust check and the volume argument agree with each other, fpylll does not. `LLL.is_reduced` on the compress and fplll outputs is consistent with the Rust exact check, and both have row norms within 54 bits of |b_1|.", "",
      "| file | sha256 | dim | max entry bits | fpylll is_reduced(0.99) |", "|:--|:--|--:|--:|:--|"]
for d in chk:
    o.append(f"| {d['file']} | `{d['sha256'][:16]}...` | {d['dim']} | {d['max_bits']} | {d['fpylll_is_reduced_delta_0_99']} |")
o += ["", "## Run plan as executed, deviations, what was not done", "",
      "- Order: fplll reference arms first on an idle host (load 0.1-0.4), then `lll_compress` and `lll_reduce_hp` on RSA-155 concurrently (06:25Z), `lll_compress` on the synthetic lattice from 06:47Z, synthetic `lll_reduce_hp` from 07:14Z, the compress repeat from 07:36Z. Up to three of our single-threaded processes ran at once on the 4-vCPU VM, with other agents' work present (load average 3-4); walls are therefore load-affected, CPU times are within 1-2 % of walls. ABBA interleaving was not applicable (one run per cell, concurrent arms).",
      "- Budget decision: the card says the synthetic instance only if time remains; cores were free, so it ran concurrently. All runs finished inside the 2 h cap; no timeout occurred.",
      "- New binary: `suite/src/bin/coprsa_dim41.rs` (not an edit of `coprsa_panel.rs`), because the panel's `cell` subcommand prints one JSON line only at the very end and would lose the reduction timing if the cap hit during the exactness certificate (which took 62 s for compress and about 390 s for hp). `lattice.rs`, `rsa_attacks.rs` and `coprsa_panel.rs` are unedited. Cross-check: at m = 4 (dim 9, RSA-155, u = 112) the new binary and the step-1 panel binary agree on dimension, entry size before/after (2047/1022 bits), reducedness and recovery.",
      "- fplll arm: fpylll 0.6.4 (cysignals 1.13.1, installed before this task; no wheel hash recorded), `LLL.reduction(A, delta=0.99)` with default eta and wrapper, in-process timing of the reduction only (matrix conversion excluded, 3 ms). Recovery for the fplll arm is only a known-answer check (the first reduced vector vanishes at the true x0), not an independent root search. `flatter` is not installed; the lane frontier reference was not measured.",
      "- Not done: no replicates on distinct synthetic N, no m other than 20, no dim >= 80, no 1024/2048-bit lattices, no replay certificate, no matched rho (not applicable to this lane), no S3 or benchrec records (none available here), `perf` counters not used.",
      "- Seeds: the manifest was frozen after `coprsa_dim41 params` generated the instances and bounds (instance generation, not a reduction); the unknown-bit rule (floor of finite bound minus 2) was fixed before any reduction. The repeat run and the choice to run the synthetic arms concurrently were not in the manifest's plan and are disclosed here.", ""]
open(f"{H}/RESULTS.md", "w").write("\n".join(o))
print("\n".join(o))
