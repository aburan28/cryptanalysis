#!/usr/bin/env python3
"""Build research/.../rsaorc/RESULTS.md from the raw timing files.

LOCAL DEVELOPMENT CHECK, not a benchmark record, [pcc:unverified].

Inputs (all under the lane directory, default
research/rsa_classical_leads_20261129/rsaorc/):
  results.json, raw/        the original run (v1): leaky, correct, and the superseded planted arms
  repair/results.json, repair/raw/   the 2026-11-29 repair run: repaired planted server, D = 0 control
  repair/REPAIR_SECTION.md  hand-written narrative, appended verbatim as the final dated section
  POST_RUN_V1.md            (optional) retained hand-written v1 observations

Step 1 (skipped with --skip-verify): every raw file's sha256 is checked against its results.json entry and the
whole analysis (all pairwise tests, A/A pairs, Friedman, drift) is recomputed from the raw bytes with the
repository's own detector.analyze and compared with the stored analysis.  A mismatch aborts.
Step 2: tables and headline statements are computed from the stored analyses; no number is typed by hand.
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import struct
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import detector as det  # noqa: E402
import run_panel as rp  # noqa: E402

LANE = "/home/user/cryptanalysis/research/rsa_classical_leads_20261129/rsaorc"
LABEL = rp.LABEL


# --------------------------------------------------------------------------
# raw loading and re-derivation
# --------------------------------------------------------------------------
def load_raw(path: str) -> dict:
    with gzip.open(path, "rb") as g:
        data = g.read()
    assert data[:8] == b"RSAORC1\n", "bad magic"
    n, k = struct.unpack("<II", data[8:16])
    off = 16
    cells = []
    for _ in range(k):
        ln = data[off]
        nm = data[off + 1: off + 1 + ln].decode()
        cells.append(nm.split("/", 1))
        off += 1 + ln
    times, resp, orders = [], [], []
    step = 4 * k + k + k
    for r in range(n):
        base = off + r * step
        times.append(list(struct.unpack_from(f"<{k}i", data, base)))
        resp.append(list(data[base + 4 * k: base + 5 * k]))
        pos = data[base + 5 * k: base + 6 * k]
        orders.append(sorted(range(k), key=lambda i: pos[i]))
    assert off + n * step == len(data), "trailing or missing bytes"
    failures = sum(1 for row in times for v in row if v < 0)
    return {"n": n, "cells": cells, "times_ns": times, "resp": resp, "orders": orders, "failures": failures}


def _close(a, b, rel=1e-9):
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return abs(a - b) <= rel * max(1.0, abs(a), abs(b))
    return a == b


def _walk_diff(a, b, path, out):
    if isinstance(a, dict) and isinstance(b, dict):
        for k in a:
            if k not in b:
                out.append(f"{path}/{k} missing in recomputation")
            else:
                _walk_diff(a[k], b[k], f"{path}/{k}", out)
    elif isinstance(a, list) and isinstance(b, list):
        if len(a) != len(b):
            out.append(f"{path} length {len(a)} vs {len(b)}")
        else:
            for i, (x, y) in enumerate(zip(a, b)):
                _walk_diff(x, y, f"{path}[{i}]", out)
    elif not _close(a, b):
        out.append(f"{path}: stored {a!r} vs recomputed {b!r}")


def verify_runs(res: dict, base: str, tag: str, log) -> dict:
    summary = {"tag": tag, "runs": 0, "sha_ok": 0, "analysis_mismatches": 0, "rounds_are_permutations": 0}
    for r in res["runs"]:
        path = os.path.join(base, r["raw_file"])
        sha = hashlib.sha256(open(path, "rb").read()).hexdigest()
        summary["runs"] += 1
        if sha == r["raw_sha256"]:
            summary["sha_ok"] += 1
        else:
            log(f"[{tag}] SHA MISMATCH {r['raw_file']}")
        raw = load_raw(path)
        k = len(raw["cells"])
        if all(sorted(o) == list(range(k)) for o in raw["orders"]):
            summary["rounds_are_permutations"] += 1
        expected = None
        if r["arm"].startswith("planted"):
            expected = lambda a, b: (a in rp.DELAYED) != (b in rp.DELAYED)  # noqa: E731
        ana = det.analyze(raw, expected)
        diffs = []
        _walk_diff(r["analysis"], json.loads(json.dumps(ana)), "analysis", diffs)
        summary["analysis_mismatches"] += len(diffs)
        log(f"[{tag}] {r['raw_file']}: sha {'ok' if sha == r['raw_sha256'] else 'MISMATCH'}, "
            f"recomputed analysis differences {len(diffs)}" + (f" first: {diffs[:3]}" if diffs else ""))
    return summary


# --------------------------------------------------------------------------
# formatting
# --------------------------------------------------------------------------
def fmt_p(lg):
    return "<1e-300" if lg < -300 else f"{10 ** lg:.2g}"


def run_row(r) -> str:
    a = r["analysis"]
    vs = ", ".join(f"{s}:{v['verdict']}" for s, v in a["servers"].items())
    if a["cross_server"]:
        vs += f", A/A:{a['cross_server']['verdict']}"
    fl = ", ".join(f"{s}:{v['n_flagged']}/{v['n_pairs']}" for s, v in a["servers"].items())
    if a["cross_server"]:
        fl += f", A/A:{a['cross_server']['n_flagged']}/{a['cross_server']['n_pairs_family']}"
    fr = ", ".join(f"{s}:{fmt_p(v['friedman']['log10_p'])}" for s, v in a["servers"].items())
    sc = ", ".join(f"{k}:{v:.1f}" for k, v in r["server_cpu_s"].items())
    la = r.get("loadavg_at_end")
    return (f"| {r['arm']}_{r['stage']}_rep{r['rep']} | {r['n_per_class']} | {r['wall_s']:.1f} | "
            f"{r['wall_s_per_server']:.1f} | {r['client_cpu_s']:.1f} | {sc} | {r['failures']} | {vs} | {fl} | {fr} |")


RUN_HEAD = ["| run | n/class | wall s | wall s/server | client CPU s | server CPU s | failures | verdict(s) | flagged pairs | Friedman p |",
            "|:--|--:|--:|--:|--:|--:|--:|:--|:--|:--|"]


def per_run_h3_rows(rows, with_note=True):
    L = ["| D us | stage | rep | n/class | expected-differ flagged | expected-same flagged | "
         "signed realised shift ns | mean abs z | max abs z (differ / same) | Friedman p | valid robust sd ns | "
         "pred. MDE ns (50%/80%) |",
         "|--:|:--|--:|--:|:--|:--|--:|--:|:--|:--|--:|:--|"]
    for r in rows:
        L.append(f"| {r['D_us']} | {r['stage']} | {r['rep']} | {r['n_per_class']} | {r['expected_differ_flagged']} | "
                 f"{r['expected_same_flagged']} | {r['mean_signed_median_diff_ns_expected_pairs']:.0f} | "
                 f"{r['mean_abs_z_expected_pairs']:.2f} | {r['max_abs_z_expected_pairs']:.2f} / "
                 f"{r['max_abs_z_expected_same_pairs']:.2f} | {fmt_p(r['friedman_log10_p'])} | "
                 f"{r['valid_robust_sigma_ns']:.0f} | {r['predicted_mde_ns_50pct_power']:.0f} / "
                 f"{r['predicted_mde_ns_80pct_power']:.0f} |")
    return L


def pooled_h3_rows(stage_res):
    L = ["| D us | replicates | expected-differ flagged (pooled) | replicates with a flag | expected-same flagged (pooled) | "
         "signed realised shift ns | shift minus D = 0 shift ns | mean abs z | max abs z (differ / same) |",
         "|--:|--:|:--|--:|:--|--:|--:|--:|:--|"]
    d0 = stage_res["by_D"].get("0")
    base = d0["mean_signed_median_diff_ns"] if d0 else 0.0
    for dk in sorted(stage_res["by_D"], key=lambda x: -int(x)):
        v = stage_res["by_D"][dk]
        L.append(f"| {dk} | {len(v['reps'])} | {v['expected_differ_flagged']}/{v['expected_differ_pairs']} | "
                 f"{v['replicates_with_a_flag']}/{len(v['reps'])} | {v['expected_same_flagged']}/{v['expected_same_pairs']} | "
                 f"{v['mean_signed_median_diff_ns']:.0f} | {v['mean_signed_median_diff_ns'] - base:.0f} | "
                 f"{v['mean_abs_z']:.2f} | {v['max_abs_z_expected_differ']:.2f} / {v['max_abs_z_expected_same']:.2f} |")
    return L


def falsification(stage_res) -> str:
    """H3 falsification clause (card): the A/A arm shows a difference at the same power as the planted D.
    The null used here is the planted arm's own no-delay structure: every expected-same pair of every D and every
    expected-differ pair of the D = 0 control."""
    d0 = stage_res["by_D"].get("0")
    nulls = [v["max_abs_z_expected_same"] for v in stage_res["by_D"].values()]
    if d0:
        nulls.append(d0["max_abs_z_expected_differ"])
    null_max = max(nulls)
    flagged_ds = [int(k) for k, v in stage_res["by_D"].items() if int(k) >= 1 and v["replicates_with_a_flag"] > 0]
    if not flagged_ds:
        return "no D >= 1 flagged in this stage, so the clause has nothing to compare"
    dmin = min(flagged_ds)
    z_at = stage_res["by_D"][str(dmin)]["mean_abs_z"]
    return (f"largest null |z| (D = 0 expected-differ pairs and all expected-same pairs) = {null_max:.2f} versus mean |z| = "
            f"{z_at:.2f} at the smallest D with a flag (D = {dmin} us): "
            + ("FALSIFIED" if null_max >= z_at else "not triggered"))


def stage_statement(stage, v) -> str:
    n = v["n_per_class"]
    d0 = v["by_D"].get("0")
    if not v["d0_control_present"]:
        return f"n = {n}/class: no D = 0 control arm in this stage; no nominal-D resolution can be stated."
    d0txt = (f"D = 0 control: {d0['expected_differ_flagged']}/{d0['expected_differ_pairs']} expected-differ pairs flagged, "
             f"signed realised shift {d0['mean_signed_median_diff_ns']:.0f} ns, max |z| {d0['max_abs_z_expected_differ']:.2f} "
             f"({'control passed' if v['d0_control_pass'] else 'CONTROL FAILED'})")
    br = v["resolution_bracket"].replace(" = none run (D = 0 is the control) us",
                                         ": no D between 0 and the smallest flagged D was run (D = 0 is the control, not flagged)")
    s = f"n = {n}/class: {d0txt}; {br}."
    if v["resolution_nominal_D_us"] is not None:
        s += (f" Realised shift at D = {v['resolution_nominal_D_us']} us: {v['realised_shift_at_smallest_flagged_ns']:.0f} ns "
              f"(minus the D = 0 value {v['realised_shift_minus_d0_at_smallest_flagged_ns']:.0f} ns).")
    return s


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--lane", default=LANE)
    ap.add_argument("--skip-verify", action="store_true")
    ap.add_argument("--out", default=None)
    ap.add_argument("--verify-log", default=None)
    a = ap.parse_args()
    lane = a.lane
    v1 = json.load(open(os.path.join(lane, "results.json")))
    rep = json.load(open(os.path.join(lane, "repair", "results.json")))
    seeds_rep = json.load(open(os.path.join(lane, "repair", "seeds.json")))
    seeds_v1 = json.load(open(os.path.join(lane, "seeds.json")))

    vlog = open(a.verify_log, "w") if a.verify_log else None

    def log(m):
        print(m, flush=True)
        if vlog:
            vlog.write(m + "\n")
            vlog.flush()

    verify = []
    if not a.skip_verify:
        verify.append(verify_runs(v1, lane, "v1", log))
        verify.append(verify_runs(rep, os.path.join(lane, "repair"), "repair", log))
        bad = sum(x["analysis_mismatches"] + (x["runs"] - x["sha_ok"]) for x in verify)
        if bad:
            log(f"ABORT: {bad} mismatches between stored analysis and raw files")
            return 2

    v1_keep = [r for r in v1["runs"] if not r["arm"].startswith("planted")]
    v1_planted = [r for r in v1["runs"] if r["arm"].startswith("planted")]
    h2 = rp.h2_summary(v1_keep)
    aa = rp.aa_summary(v1_keep)
    h3 = rp.h3_summary(rep["runs"])
    h3_old = rp.h3_summary(v1_planted)
    env = v1["environment"]
    renv = rep["environment"]

    L = []
    w = L.append
    w("# RSAORC timing-detector panel: results")
    w("")
    w(f"**{LABEL}.** Produced by `tools/rsa_oracle/run_panel.py` in a shared container; no S3, no benchrec record, no "
      "replay certificate, no validator report, no matched rho. Nothing here is a leaderboard or benchmark claim and "
      "nothing here concerns a deployed system.")
    w("")
    w("**Status after the 2026-11-29 repair (see the final section).** The original planted arms are superseded: the "
      "planted server ran a spin and two clock reads only on the bad-padding path, so it leaked at D = 0 and the "
      "\"resolution <= 1 us\" headline was wrong. H3 below comes from a repaired server, a D = 0 control and fresh seeds. "
      "H2 is `not_tested`.")
    w("")
    w("## Setup")
    w("")
    w(f"- host: {env['cpu_model']}, {env['cpus']} CPUs, Python {env['python']}, cryptography {env['cryptography']}, "
      f"bundled {env.get('cryptography_openssl')}, system libcrypto {env.get('system_libcrypto')}")
    w(f"- client pinned to CPU {env['client_affinity']}, servers to CPU {env['server_cpu']} (same CPU for every "
      "server, so A and B differ only by process); no frequency control available (no cpufreq in this container); "
      "other agents' jobs shared the container during both runs and were not pinned away from these CPUs")
    w("- servers: loopback 127.0.0.1, throwaway 2048-bit key from a frozen seed (seeded `random.Random` primes: "
      "reproducible, not secret), same key on every server of an arm")
    w("- raw RSA for `leaky`/`planted` is system libcrypto `RSA_private_decrypt(RSA_NO_PADDING)` via ctypes, "
      "then unpadding in Python; `correct` is `cryptography` PKCS1v15 decrypt (bundled OpenSSL) with "
      "implicit rejection and a constant response byte")
    w("- `planted` (repaired): every request runs `spin_us(delay * (1 - valid))`, so both paths make the same calls "
      "(one `perf_counter_ns` for the deadline, one for the loop test) and `--delay-us 0` has no planted delay and no "
      "path asymmetry by construction")
    w(f"- classes ({len(v1['panel']['classes'])}): " + ", ".join(v1["panel"]["classes"]))
    w("- test: Mann-Whitney U (pure Python, normal approx.) per class pair, Bonferroni over the pairs of its family "
      "(21 within a server, 7 across the A/A servers); verdict `distinguishable` iff adjusted p < 0.001; "
      "Friedman test across classes (rounds as blocks) reported separately")
    w(f"- seeds (policy isogeny-labs/experiment-seeds/v1, MT19937): original run `seeds.json` base {seeds_v1['base_seed']} "
      f"(leaky, correct); repair run `repair/seeds.json` base {seeds_rep['base_seed']} (planted ladder); both written "
      "before any server started")
    w("- time recorded for every run: wall seconds and CPU seconds (client process, and each server process from "
      "`/proc/<pid>/stat`)")
    w("")
    w("## Runs")
    w("")
    w("### Original run (leaky and correct arms; unchanged server code paths)")
    w("")
    L.extend(RUN_HEAD)
    for r in v1_keep:
        w(run_row(r))
    w("")
    w("### Repair run (planted ladder, repaired server, D = 0 control, fresh seeds)")
    w("")
    L.extend(RUN_HEAD)
    for r in rep["runs"]:
        w(run_row(r))
    w("")
    w(f"Repair run total wall {rep['total_wall_s']:.0f} s; load average at start {rep['environment'].get('loadavg_at_start')}.")
    w("")
    w("## H1 (Bleichenbacher driver, positive control)")
    w("")
    w("**not_tested.** The adaptive driver is out of scope for this run. The `leaky` server exposes the oracle "
      "(one-byte response 0x01 ok, 0x02 bad padding, 0x03 short message) for a later driver.")
    w("")
    w("## H2 (negative control)")
    w("")
    w(f"**Outcome: {h2['outcome']}.** The card's H2 names rustls 0.23.x and Go `crypto/rsa` with an A/A pair of rustls "
      "servers; none was built or run. The only correct-arm server that was run is a different library "
      "(cryptography/OpenSSL), so it does not decide H2.")
    w("")
    so = h2["substitute_observation"]
    w("### Separate observation: cryptography 50.0.1 / OpenSSL 4.0.2 (not an H2 result)")
    w("")
    w(f"Pairwise result: {so['pairwise_result']}. Secondary Friedman test across the 7 classes at n = 10^5: "
      + "; ".join(f"A p = {x['A']:.2g}, B p = {x['B']:.2g}" for x in so["friedman_p_at_card_n"])
      + f". Status: {so['status']}.")
    w("")
    w("| stage | rep | n/class | A verdict (flagged) | A Friedman p | B verdict (flagged) | B Friedman p | A/A verdict (flagged of 7) |")
    w("|:--|--:|--:|:--|--:|:--|--:|:--|")
    for p in h2["runs"]:
        w(f"| {p['stage']} | {p['rep']} | {p['n_per_class']} | {p['A_verdict']} ({p['A_flagged']}) | {p['A_friedman_p']:.2g} | "
          f"{p['B_verdict']} ({p['B_flagged']}) | {p['B_friedman_p']:.2g} | {p['AA_verdict']} ({p['AA_flagged']}) |")
    w("")
    w(f"A/A false-positive floor over {aa['n_pairs']} cross-server same-class pairs: "
      f"{aa['flagged_after_bonferroni']} flagged after Bonferroni; raw p<0.05: {aa['raw_p_lt_0.05']} "
      f"(null expectation {aa['expected_under_null']['raw_p_lt_0.05']:.2f}); raw p<0.001: {aa['raw_p_lt_0.001']} "
      f"(null expectation {aa['expected_under_null']['raw_p_lt_0.001']:.3f}); largest |median difference| "
      f"{aa['max_abs_median_diff_ns']:.0f} ns. Pairs within one run share a clock and are not independent. "
      "This floor is for the OpenSSL pair, not for rustls.")
    w("")
    w("## H3 (sensitivity, planted delay on the bad-padding path), repair run")
    w("")
    w("Per run:")
    w("")
    L.extend(per_run_h3_rows(h3["by_D"]))
    w("")
    for stage in ("n1", "n2"):
        v = h3["resolution"].get(stage)
        if not v:
            continue
        w(f"Pooled over replicates, n = {v['n_per_class']}/class (signed realised shift = median of the bad-padding-path "
          "class minus median of the valid-path class, mean over the 12 expected-differ pairs):")
        w("")
        L.extend(pooled_h3_rows(v))
        w("")
    w("**Headline (computed from the tables above):**")
    w("")
    for stage in ("n1", "n2"):
        v = h3["resolution"].get(stage)
        if v:
            w(f"- {stage}: {stage_statement(stage, v)}")
    w("")
    w("Resolution here means the preregistered rule in `repair/seeds.json` (`panel.resolution_rule`): " + rp.RESOLUTION_RULE)
    w("")
    w("The predicted z assumes a small location shift in normal noise; obs/pred is informative only near the detection "
      "threshold. The realised shift is not D; it is measured directly from the medians (at D = 3 and 10 us it is within "
      "about 0.1 us of D; at D = 1 us it came out below 1 us, which is within about two median standard errors and was "
      "not investigated further).")
    w("")
    w("H3 falsification clause (the card: the A/A arm shows a difference at the power of the planted D), evaluated on the "
      "planted arm's own nulls:")
    w("")
    for stage in ("n1", "n2"):
        v = h3["resolution"].get(stage)
        if v:
            w(f"- {stage}: {falsification(v)}")
    w("")
    w("The measured resolution is for this loopback client/server pair (a Python server process in a shared container); "
      "it is not the resolution against a TLS stack or a remote host.")
    w("")
    w("## Observations retained from the original run (checked by the independent verifier against the raw files)")
    w("")
    w("- **H2 substitute: pairwise verdict vs Friedman.** On the cryptography/OpenSSL server the preregistered pairwise "
      "rule gives `not_distinguishable` in all four runs, while the secondary Friedman test is below 0.001 on both servers "
      "at n = 10^5 (see the table above). Mean ranks differ from the null value 4.0 by at most 0.03, with `empty_msg` "
      "and `other_len` lowest on both servers. Unresolved weak signal (message-length dependence or a non-stationarity "
      "artefact); not a finding; would need fresh seeds and a replicate.")
    drift_rng = {}
    for st in ("n1", "n2"):
        vals = [x["log10_p"] for r in v1_keep if r["arm"] == "correct" and r["stage"] == st
                for sv in r["analysis"]["servers"].values() for x in sv["drift_first_vs_second_half"]]
        drift_rng[st] = (max(vals), min(vals))  # (closest to 0, most negative), computed from the stored analyses
    w("- **Non-stationarity.** First-half versus second-half drift of the same cell gives log10 p between "
      f"{drift_rng['n1'][0]:.1f} and {drift_rng['n1'][1]:.1f} at "
      f"n = 10^4 and between {drift_rng['n2'][0]:.1f} and {drift_rng['n2'][1]:.1f} at n = 10^5 across both OpenSSL "
      "servers (A and B) in the original run; the host clock or load "
      "drifts over a run, so pairwise p-values are indicative only. The interleaved design makes drift common to all cells "
      "of a round. The repair run's drift is in `repair/results.json` (`drift_first_vs_second_half`).")
    leaky = [r for r in v1_keep if r["arm"] == "leaky"][0]
    w(f"- **Leaky positive control.** {leaky['analysis']['servers']['leaky']['n_flagged']} of 21 class pairs flagged at "
      "n = 10^4; the response byte also differs by class (ok 0x01, bad padding 0x02, short message 0x03).")
    w(f"- **Run bookkeeping.** Original run: {len(v1['runs'])} runs, {sum(r['failures'] for r in v1['runs'])} failed queries, "
      f"total wall {v1['total_wall_s']:.0f} s. Repair run: {len(rep['runs'])} runs, "
      f"{sum(r['failures'] for r in rep['runs'])} failed queries, total wall {rep['total_wall_s']:.0f} s. Raw data is in "
      "`raw/` and `repair/raw/` (object store, not Git).")
    w("")
    w("## Limits and failures")
    w("")
    lims = [
        "single machine, shared container, 4 vCPUs; no frequency control, no isolation tier; other agents' jobs ran in the "
        "same container during both runs (unpinned processes were seen on CPUs 0-3; the 1-minute load average at the end of "
        f"the repair runs ranged from {min(r['loadavg_at_end'][0] for r in rep['runs']):.1f} to "
        f"{max(r['loadavg_at_end'][0] for r in rep['runs']):.1f})",
        "replication is thin: the original correct arm has 3 n = 10^4 replicates and one n = 10^5 run; in the repair run "
        "D = 0 and D = 1 have 3 replicates at n = 10^4 and one run at n = 10^5, every other D one run",
        "`correct` is cryptography/OpenSSL (implicit rejection) on loopback, not rustls or Go: H2 is `not_tested`",
        "`leaky` and `planted` use a different private-key engine (system libcrypto raw op + Python unpadding) from "
        "`correct`, so absolute timings are not comparable across those arms; only within-arm contrasts are meaningful",
        "the planted delay is an integer-microsecond Python busy-wait, so no D between 0 and 1 us was run; the resolution "
        "in nominal D is bracketed only at the granularity of the ladder (0, 1, 3, 10, 100, 1000 us)",
        "the Mann-Whitney test assumes exchangeable samples; autocorrelated, drifting timing noise inflates z, so p-values "
        "are indicative; the interleaved design, the D = 0 control and the expected-same pairs are the protections",
        "H1 (Bleichenbacher driver) not built; stage 2 (10^5) was preregistered only for the arms listed in each seeds.json",
        "the original-run stage-2 skip list, the 120 s rule and the conditional D ladder were the implementer's additions to "
        "the card, frozen in seeds.json before the data; the repair run drops the conditional rule",
        "no benchrec record, S3 upload, replay certificate or validator report: local development check",
        "no matched rho or other arm: an instrument check, not an ECDLP/IC comparison",
    ]
    for item in lims:
        w(f"- {item}")
    w("")
    w("## Superseded: original planted results (server leaked at D = 0)")
    w("")
    w("These rows come from `results.json` and `raw/planted*` of the original run, whose server called "
      "`spin_us(delay)` and so read the clock twice only on the bad-padding path. Every row includes that "
      "asymmetry, about 1.6 us in the verifier's D = 0 control, and no D = 0 arm was run. Kept for the record; "
      "do not cite their `resolution <= 1 us` statement.")
    w("")
    L.extend(per_run_h3_rows(h3_old["by_D"]))
    w("")
    if os.path.exists(os.path.join(lane, "repair", "REPAIR_SECTION.md")):
        w(open(os.path.join(lane, "repair", "REPAIR_SECTION.md")).read().rstrip("\n"))
        w("")
    w("## Files")
    w("")
    w("`seeds.json`, `results.json`, `raw/*.bin.gz` (original run); `repair/seeds.json`, `repair/results.json`, "
      "`repair/raw/*.bin.gz`, `repair/run.log`, `repair/verify_from_raw.log` (repair run and the raw re-derivation); "
      "`RESULTS.md` (this file, generated by `tools/rsa_oracle/make_results.py`); `VERIFY.md` (the independent "
      "verifier's report on the original run). Raw format: `run_panel.save_raw`; sha256 in each `results.json`. "
      "Raw files exceed the 64 KiB artifact threshold and belong in the object store, not in Git.")
    out = a.out or os.path.join(lane, "RESULTS.md")
    open(out, "w").write("\n".join(L) + "\n")
    log(f"wrote {out}")
    if verify:
        log(json.dumps(verify))
    json.dump({"h2": h2, "h3_repair": h3["resolution"], "aa": {k: v for k, v in aa.items() if k != "pairs"}},
              open(os.path.join(lane, "repair", "summary.json"), "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
