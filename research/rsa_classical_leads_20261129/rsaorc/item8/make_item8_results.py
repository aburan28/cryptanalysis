#!/usr/bin/env python3
"""Item 8 aggregator: re-derives every number from the raw files, applies the frozen decision rule of PROTOCOL.md,
writes results.json and RESULTS.md.

LOCAL DEVELOPMENT CHECK, not a benchmark record, [pcc:unverified].

Reads seeds.json, run_results.json (and run_results_exploratory.json when present) and raw/*.bin.gz (RSAORC1), checks
each raw sha256, recomputes the 7-class analysis with tools/rsa_oracle/detector.py, aborts if the Friedman p or the
flag count differs from the runner's, then applies the rule.  No number in RESULTS.md is typed by hand.
"""
from __future__ import annotations

import gzip
import hashlib
import json
import math
import os
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, "/home/user/cryptanalysis/tools/rsa_oracle")
import detector as det  # noqa: E402
import rsaorc_stats as st  # noqa: E402

LABEL = "local development check, not a benchmark record, [pcc:unverified]"
CONFORMANT = ("valid", "other_len", "empty_msg")
SHARED = ("valid", "bad_header", "zero_early", "no_zero", "short_pad")
SEEDS_SHA = "a95472825fc1a92bbbab2d35543ae092d22f0d7759e1e28b10313e5576e2a801"
PROTOCOL_SHA = "560d6cf210f8b11003da8d25befdbfda9f59e1d99d8c193d1ab89b27565b9709"


def load_raw(path: str) -> dict:
    data = gzip.open(path, "rb").read()
    if data[:8] != b"RSAORC1\n":
        raise SystemExit(f"{path}: bad magic")
    n, k = struct.unpack_from("<II", data, 8)
    off = 16
    names = []
    for _ in range(k):
        ln = data[off]
        names.append(data[off + 1:off + 1 + ln].decode())
        off += 1 + ln
    times, resp, pos = [], [], []
    for _ in range(n):
        times.append(list(struct.unpack_from(f"<{k}i", data, off)))
        off += 4 * k
        resp.append(list(data[off:off + k]))
        off += k
        pos.append(list(data[off:off + k]))
        off += k
    return {"n": n, "cells": [nm.split("/") for nm in names], "times_ns": times, "resp": resp, "pos": pos,
            "failures": sum(1 for r in times for v in r if v < 0)}


def fisher(ps):
    q = -2.0 * sum(math.log(max(p, 1e-300)) for p in ps)
    p, lg = st.chi2_sf(q, 2 * len(ps))
    return {"Q": q, "df": 2 * len(ps), "p": p, "log10_p": lg}


def fmt_p(p):
    return f"{p:.3g}"


def process(runs_file: str, outdir: str, verify: bool = True):
    rr = json.load(open(os.path.join(outdir, runs_file)))
    out = []
    for run in rr["runs"]:
        rawp = os.path.join(outdir, run["raw_file"])
        sha = hashlib.sha256(open(rawp, "rb").read()).hexdigest()
        if sha != run["raw_sha256"]:
            raise SystemExit(f"{rawp}: sha256 mismatch")
        raw = load_raw(rawp)
        raw["orders"] = [[0] * len(raw["cells"]) for _ in range(raw["n"])]  # not used by analyze()
        raw["failures"] = raw["failures"]
        ana = det.analyze(raw)
        sv, sv0 = ana["servers"]["correct"], run["analysis"]["servers"]["correct"]
        if verify:
            if abs(math.log10(sv["friedman"]["p"]) - math.log10(sv0["friedman"]["p"])) > 1e-9 or \
               sv["n_flagged"] != sv0["n_flagged"] or sv["friedman"]["Q"] != sv0["friedman"]["Q"]:
                raise SystemExit(f"{run['run_id']}: recomputed analysis differs from the runner's")
        cl = [c for c in det.CLASSES]
        pairs = sv["pairs"]
        conf_pairs = [p for p in pairs if p["a"].split("/")[1] in CONFORMANT and p["b"].split("/")[1] in CONFORMANT]
        out.append({
            "run_id": run["run_id"], "seq": run["seq"], "variant": run["variant"], "rep": run["rep"],
            "n_per_class": run["n_per_class"], "wall_s": run["wall_s"], "client_cpu_s": run["client_cpu_s"],
            "server_cpu_s": run["server_cpu_s"], "failures": run["failures"],
            "loadavg_before": run["loadavg_before"], "loadavg_after": run["loadavg_after"],
            "cpu_busy_fraction_over_run": run["cpu_busy_fraction_over_run"],
            "raw_file": run["raw_file"], "raw_sha256": run["raw_sha256"],
            "friedman_p": sv["friedman"]["p"], "friedman_log10_p": sv["friedman"]["log10_p"],
            "friedman_Q": sv["friedman"]["Q"],
            "mean_ranks": dict(zip(sv["friedman"]["classes"], sv["friedman"]["mean_ranks"])),
            "n_pairs": sv["n_pairs"], "n_flagged": sv["n_flagged"], "verdict": sv["verdict"],
            "flagged_pairs": [f"{p['a'].split('/')[1]} vs {p['b'].split('/')[1]}" for p in pairs if p["flagged"]],
            "min_p_adj": min(p["p_adj"] for p in pairs),
            "conformant_pairs": [{"pair": f"{p['a'].split('/')[1]} vs {p['b'].split('/')[1]}", "p_adj": p["p_adj"],
                                  "median_diff_ns": p["median_diff_ns"], "flagged": p["flagged"]} for p in conf_pairs],
            "class_median_ns": {c: ana["cells"][f"correct/{c}"]["median_ns"] for c in cl},
            "class_robust_sigma_ns": {c: ana["cells"][f"correct/{c}"]["robust_sigma_ns"] for c in cl},
            "max_abs_drift_log10_p": min(d["log10_p"] for d in sv["drift_first_vs_second_half"]),
            "recomputed_matches_runner": verify,
        })
    return rr, out


def decide(runs):
    prim = [r for r in runs if r["n_per_class"] == 10000]
    orig = sorted([r for r in prim if r["variant"] == "orig"], key=lambda r: r["rep"])
    uni = sorted([r for r in prim if r["variant"] == "uniform"], key=lambda r: r["rep"])
    complete = len(orig) == 3 and len(uni) == 3
    U = complete and all(r["friedman_p"] > 0.01 for r in uni)
    O = complete and all(r["friedman_p"] < 0.001 for r in orig)
    if U and O:
        outcome = "CLOSED"
        sentence = ("The signal is plaintext-length dependence on the Python/OpenSSL side and the observation closes.")
    else:
        outcome = "OPEN"
        sentence = "The observation stays open and is disclosure-governed."
    if not complete:
        label = "incomplete schedule"
    elif not O:
        label = "O false: the original signal was not reproduced at n = 10^4 in every replicate" + \
                ("" if U else "; U also false")
    elif not U:
        label = "O true, U false: the signal survives uniform length"
    else:
        label = "O true, U true"
    return {"complete": complete, "U_uniform_all_p_gt_0.01": U, "O_orig_all_p_lt_0.001": O, "outcome": outcome,
            "sentence": sentence, "sub_case_label": label,
            "friedman_p_orig": [r["friedman_p"] for r in orig], "friedman_p_uniform": [r["friedman_p"] for r in uni]}


def table(runs):
    L = ["| run | variant | rep | n/class | wall s | client CPU s | server CPU s | failures | Friedman Q (6 df) | Friedman p | flagged / 21 | min adj p | loadavg start | loadavg end |",
         "|:--|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|:--|:--|"]
    for r in runs:
        L.append(f"| {r['run_id']} | {r['variant']} | {r['rep']} | {r['n_per_class']} | {r['wall_s']:.1f} | "
                 f"{r['client_cpu_s']:.1f} | {r['server_cpu_s']:.1f} | {r['failures']} | {r['friedman_Q']:.2f} | "
                 f"{fmt_p(r['friedman_p'])} | {r['n_flagged']}/{r['n_pairs']} | {fmt_p(r['min_p_adj'])} | "
                 f"{r['loadavg_before'].split()[0]} | {r['loadavg_after'].split()[0]} |")
    return "\n".join(L)


def ranks_table(runs):
    cl = det.CLASSES
    L = ["| run | " + " | ".join(cl) + " |", "|:--|" + "--:|" * len(cl)]
    for r in runs:
        L.append(f"| {r['run_id']} | " + " | ".join(f"{r['mean_ranks'][c]:.3f}" for c in cl) + " |")
    return "\n".join(L)


def main():
    seeds_sha = hashlib.sha256(open(os.path.join(HERE, "seeds.json"), "rb").read()).hexdigest()
    proto_sha = hashlib.sha256(open(os.path.join(HERE, "PROTOCOL.md"), "rb").read()).hexdigest()
    if seeds_sha != SEEDS_SHA:
        raise SystemExit("seeds.json changed since freezing")
    rr, runs = process("run_results.json", HERE)
    dec = decide(runs)
    fisher_by_variant = {}
    for v in ("orig", "uniform"):
        ps = [r["friedman_p"] for r in runs if r["variant"] == v and r["n_per_class"] == 10000]
        if ps:
            fisher_by_variant[v] = fisher(ps)
    shared_delta = {}
    for rep in (0, 1, 2):
        o = next((r for r in runs if r["variant"] == "orig" and r["rep"] == rep), None)
        u = next((r for r in runs if r["variant"] == "uniform" and r["rep"] == rep), None)
        if o and u:
            shared_delta[rep] = {c: u["class_median_ns"][c] - o["class_median_ns"][c] for c in SHARED}
    expl = None
    expl_runs = []
    if os.path.exists(os.path.join(HERE, "run_results_exploratory.json")):
        err, expl_runs = process("run_results_exploratory.json", HERE)
        expl = {"runs": expl_runs, "total_wall_s": err["total_wall_s"], "label": "exploratory, never enters the decision"}
    res = {
        "label": LABEL, "item": "item 8, plaintext-length discriminator (RED_TEAM finding 16)",
        "seeds_sha256": seeds_sha, "protocol_sha256_at_aggregation": proto_sha,
        "protocol_sha256_when_frozen": PROTOCOL_SHA,
        "loadavg_start_of_schedule": rr["loadavg_start"], "total_wall_s": rr["total_wall_s"],
        "decision": dec, "runs": runs, "fisher_combined_p_by_variant": fisher_by_variant,
        "shared_class_median_shift_uniform_minus_orig_ns": shared_delta, "exploratory": expl,
    }
    json.dump(res, open(os.path.join(HERE, "results.json"), "w"), indent=1)

    prim = [r for r in runs if r["n_per_class"] == 10000]
    md = []
    md.append("# RSAORC item 8: plaintext-length discriminator, results\n")
    md.append(f"**{LABEL}.** Produced by `run_item8.py` in a shared container, one loopback `server.py --mode correct` "
              "per run, throwaway seeded key. No S3, no benchrec record, no replay certificate, no validator report, no "
              "matched rho. Protocol and decision rule: [PROTOCOL.md](PROTOCOL.md), frozen before the first run "
              f"(`seeds.json` sha256 `{seeds_sha}`). Every number below is recomputed from `raw/*.bin.gz` by "
              "`make_item8_results.py` and agrees with the runner's.\n")
    md.append("## Decision (preregistered, applied as written)\n")
    md.append(f"- Friedman p, orig (rep 0, 1, 2): {', '.join(fmt_p(p) for p in dec['friedman_p_orig'])}")
    md.append(f"- Friedman p, uniform (rep 0, 1, 2): {', '.join(fmt_p(p) for p in dec['friedman_p_uniform'])}")
    md.append(f"- U (all three uniform p > 0.01): **{dec['U_uniform_all_p_gt_0.01']}**")
    md.append(f"- O (all three orig p < 0.001): **{dec['O_orig_all_p_lt_0.001']}**")
    md.append(f"- Outcome: **{dec['outcome']}**. {dec['sentence']}")
    md.append(f"- Sub-case label (label only, not a rule): {dec['sub_case_label']}.\n")
    md.append("## Primary runs (n = 10^4 per class, order A B B A A B, A = orig, B = uniform)\n")
    md.append(table(prim) + "\n")
    md.append(f"Schedule total wall {rr['total_wall_s']:.0f} s; load average at start of the schedule: {rr['loadavg_start']}.\n")
    md.append("Mean Friedman ranks per class (null value 4.0):\n")
    md.append(ranks_table(prim) + "\n")
    md.append("## Reported, not decision rules\n")
    for v, f in fisher_by_variant.items():
        md.append(f"- Fisher combined p over the three {v} replicates: Q = {f['Q']:.2f} on {f['df']} df, p = {fmt_p(f['p'])}.")
    md.append("- Flagged pairs (Bonferroni over 21, adjusted p < 0.001): " +
              "; ".join(f"{r['run_id']}: {r['n_flagged']}" + (f" ({', '.join(r['flagged_pairs'])})" if r["flagged_pairs"] else "")
                        for r in prim) + ".")
    md.append("- Within-run conformant-class pairs (valid, other_len, empty_msg; in `uniform` these three are constructed "
              "identically): adjusted p / median difference in ns:")
    for r in prim:
        md.append(f"  - {r['run_id']}: " + ", ".join(f"{c['pair']} p_adj {fmt_p(c['p_adj'])} ({c['median_diff_ns']:+.0f} ns)"
                                                      for c in r["conformant_pairs"]))
    md.append("- Median round trip per class (ns):\n")
    md.append("| run | " + " | ".join(det.CLASSES) + " |")
    md.append("|:--|" + "--:|" * len(det.CLASSES))
    for r in prim:
        md.append(f"| {r['run_id']} | " + " | ".join(f"{r['class_median_ns'][c]:.0f}" for c in det.CLASSES) + " |")
    md.append("\n- Paired shift (uniform minus orig, same replicate) of the median of the five byte-identical-workload classes (ns): " +
              "; ".join(f"rep {k}: " + ", ".join(f"{c} {v:+.0f}" for c, v in d.items()) for k, d in shared_delta.items()) + ".")
    md.append("- Worst first-versus-second-half drift of one cell (log10 p): " +
              ", ".join(f"{r['run_id']} {r['max_abs_drift_log10_p']:.1f}" for r in prim) + ".\n")
    if expl:
        md.append("## Exploratory arm (n = 10^5 per class, one pair; never enters the decision)\n")
        md.append(table(expl_runs) + "\n")
        md.append("Mean Friedman ranks:\n")
        md.append(ranks_table(expl_runs) + "\n")
        md.append("Conformant-class pairs and flags: " + "; ".join(
            f"{r['run_id']}: flagged {r['n_flagged']}/21" + (f" ({', '.join(r['flagged_pairs'])})" if r["flagged_pairs"] else "")
            for r in expl_runs) + ".\n")
        md.append("One replicate per variant: this pair is a look, not a replication of the earlier n = 10^5 observation.\n")
    md.append("## Limits\n")
    md.append("- One host, one key, one pinned client/server CPU pair, no frequency control, a shared container; load "
              "average is recorded per run and not corrected for.\n"
              "- Samples within a round are not independent across classes (as in every earlier run); the pairwise p-values "
              "are indicative, which is why the rule uses the Friedman test as preregistered.\n"
              "- The three conformant classes of `uniform` differ only by stream; a Friedman signal there would not be a "
              "length effect.\n"
              "- The decision rule has two conjuncts; at n = 10^4 the earlier original-class runs did not reach p < 0.001 "
              "(PROTOCOL.md, 'Known before the first run').\n"
              "- Local development check, not a benchmark record, [pcc:unverified]; nothing here is a claim about any "
              "deployed system.\n")
    open(os.path.join(HERE, "RESULTS.md"), "w").write("\n".join(md))
    print(json.dumps(dec, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
