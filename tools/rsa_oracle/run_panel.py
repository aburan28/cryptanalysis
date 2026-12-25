#!/usr/bin/env python3
"""RSAORC panel runner: LEAD-4 timing-detector half (H2, H3; H1 not built).

LOCAL DEVELOPMENT CHECK, not a benchmark record, [pcc:unverified].

SCOPE: starts loopback test servers (127.0.0.1 only) with throwaway seeded
keys, runs tools/rsa_oracle/detector.py against them, stops every server it
started.  No network beyond 127.0.0.1, no real keys.

Repair (2026-11-29): the planted server now makes identical calls on both paths and
the panel has a planted D = 0 control arm.  `--only planted --base-seed <fresh>` runs
just the planted ladder under fresh frozen seeds; tools/rsa_oracle/make_results.py
builds the combined RESULTS.md from the original run and the repair run, re-deriving
every analysis from the raw files.

Order of operations
  1. write <outdir>/seeds.json (PRNG, base seed, one derived seed per logical
     stream, panel definition, source hashes) BEFORE any server starts;
  2. re-read seeds.json from disk and use only what it contains;
  3. stage 1: n1 = 10^4 samples per class for each arm;
  4. stage 2: n2 = 10^5 samples per class, only for arms preregistered for it
     in seeds.json and only if the stage-1 run took < 120 s per server;
  5. write results.json and RESULTS.md.

Raw data: <outdir>/raw/<run>.bin.gz, layout in save_raw().
"""
from __future__ import annotations

import argparse
import atexit
import gzip
import hashlib
import json
import os
import platform
import select
import signal
import struct
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import detector as det  # noqa: E402

DEFAULT_OUT = "/home/user/cryptanalysis/research/rsa_classical_leads_20261129/rsaorc"
BASE_SEED = 20261129
CLIENT_CPU, SERVER_CPU = 0, 2
LABEL = "local development check, not a benchmark record, [pcc:unverified]"
DELAYED = {"bad_header", "zero_early", "no_zero", "short_pad"}  # bad-padding classes in planted mode

REQUIRED_D = [1000, 100, 10]
CONDITIONAL_D = [3, 1, 0]  # v1 ran 3 and 1 only while the previous D was flagged; the repair runs all of them
                           # unconditionally, and D = 0 is the no-planted-delay control (identical calls on both paths)
STAGE2_ARMS = ["correct", "planted10", "planted3", "planted1", "planted0"]
STAGE2_SKIPPED = {"leaky": "flagged at 10^4 by a wide margin; saves about 6 min",
                  "planted1000": "flagged at 10^4 by a wide margin; saves about 6 min",
                  "planted100": "flagged at 10^4 by a wide margin; saves about 10 min"}
STAGE1_REPS = {"correct": [0, 1, 2], "planted1": [0, 1, 2], "planted0": [0, 1, 2]}  # independent replicates; others rep 0
STAGE2_REP = 10


# --------------------------------------------------------------------------
# seeds manifest
# --------------------------------------------------------------------------
def all_arm_names(only: str = "all"):
    names = ["leaky", "correct"] + [f"planted{d}" for d in REQUIRED_D + CONDITIONAL_D]
    if only == "planted":
        names = [a for a in names if a.startswith("planted")]
    return names


RESOLUTION_RULE = ("per stage: the resolution in nominal D is the smallest D >= 1 us such that EVERY replicate of that D "
                   "has at least one expected-differ pair flagged (adjusted p < 0.001) AND the D = 0 control arm of the "
                   "same stage has 0 flagged expected-differ pairs over all its replicates; if the D = 0 control flags "
                   "any expected-differ pair, no nominal-D resolution is claimed (the planted offset is not removed). "
                   "The realised shift is reported separately as the mean abs median difference minus the D = 0 value.")


def build_manifest(n1: int, n2: int, smoke: bool, base_seed: int = BASE_SEED, only: str = "all") -> dict:
    streams = {"rsaorc/key/0": det.derive_seed(base_seed, "rsaorc/key/0")}
    runs = []
    for arm in all_arm_names(only):
        for stage, reps in (("n1", STAGE1_REPS.get(arm, [0])), ("n2", [STAGE2_REP])):
            if stage == "n2" and arm not in STAGE2_ARMS:
                continue
            for rep in reps:
                runs.append({"arm": arm, "stage": stage, "rep": rep})
                for c in det.CLASSES:
                    s = f"rsaorc/{arm}/{c}/{rep}"
                    streams[s] = det.derive_seed(base_seed, s)
                s = f"rsaorc/{arm}_{stage}/order/{rep}"
                streams[s] = det.derive_seed(base_seed, s)
    src = {}
    for f in ("server.py", "detector.py", "rsaorc_stats.py", "run_panel.py"):
        src[f] = hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest()
    return {
        "policy": "isogeny-labs/experiment-seeds/v1", "label": LABEL,
        "prng": "Python random.Random (Mersenne Twister MT19937), seeded with the stream seed",
        "base_seed": base_seed,
        "derivation": "seed = int.from_bytes(sha256(b'isogeny-labs/experiment-seeds/v1|<base>|<stream>')[:8], 'big')",
        "stream_naming": "rsaorc/<arm>/<class>/<replicate> (ciphertext classes; paired: identical bytes go to every "
                         "server in an arm), rsaorc/<arm>_<stage>/order/<replicate> (visiting order of cells in a round), "
                         "rsaorc/key/0 (throwaway 2048-bit RSA key shared by every server)",
        "key_note": "key material is seeded and reproducible by design; throwaway, not secret",
        "streams": streams,
        "panel": {
            "classes": det.CLASSES, "class_doc": det.CLASS_DOC, "n1": n1, "n2": n2, "smoke": smoke,
            "only": only,
            "arms": {
                "leaky": "mode leaky, one server",
                "correct": "mode correct on two ports (A, B), same key, interleaved; A/A = A vs B on the same class",
                **{f"planted{d}": f"mode planted, D={d} us on the bad-padding path"
                   + (" (control: spin_us(0) on both paths, no planted delay)" if d == 0 else "")
                   for d in REQUIRED_D + CONDITIONAL_D},
            },
            "required_D_us": REQUIRED_D,
            "conditional_D_us": CONDITIONAL_D,
            "conditional_rule": "none in the repair: every D in required + conditional is run unconditionally "
                                "(v1 stopped the ladder while the previous D was flagged)",
            "resolution_rule": RESOLUTION_RULE,
            "d0_control_pass_rule": "the D = 0 arm must show 0 flagged expected-differ pairs; any flag means the planted "
                                    "server still has a path asymmetry and the H3 resolution claim is withdrawn",
            "planted_server": "repaired: spin_us(delay * (1 - valid)) on every request, identical calls on both paths",
            "stage1_replicates": {a: STAGE1_REPS.get(a, [0]) for a in all_arm_names()},
            "stage2_arms": STAGE2_ARMS, "stage2_rep": STAGE2_REP, "stage2_skipped": STAGE2_SKIPPED,
            "stage2_rule": "run n2 only if stage-1 wall time per server < 120 s (arm wall / number of servers)",
            "warmup_rounds": 300, "alpha_after_correction": det.ALPHA,
            "verdict_rule": "distinguishable iff some Bonferroni-adjusted pairwise Mann-Whitney p < 0.001",
            "client_cpu": CLIENT_CPU, "server_cpu": SERVER_CPU,
            "planted_expected_differ": "pair differs iff exactly one class is in " + ",".join(sorted(DELAYED)),
            "runs": runs,
        },
        "source_sha256": src,
    }


# --------------------------------------------------------------------------
# server management
# --------------------------------------------------------------------------
PROCS: list = []


def _kill_all():
    for p in PROCS:
        if p.poll() is None:
            p.terminate()
    deadline = time.time() + 5
    for p in PROCS:
        try:
            p.wait(max(0.1, deadline - time.time()))
        except subprocess.TimeoutExpired:
            p.kill()
            p.wait()


atexit.register(_kill_all)
for _sig in (signal.SIGINT, signal.SIGTERM):
    signal.signal(_sig, lambda *_: (_kill_all(), sys.exit(130)))


def start_server(mode: str, key_seed: int, delay_us: int = 0, cpu=SERVER_CPU, handler_timing: bool = False):
    cmd = [sys.executable, os.path.join(HERE, "server.py"), "--mode", mode, "--key-seed", str(key_seed),
           "--delay-us", str(delay_us), "--port", "0"]
    if handler_timing:
        cmd.append("--handler-timing")
    if cpu is not None:
        cmd += ["--cpu", str(cpu)]
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    PROCS.append(p)
    r, _, _ = select.select([p.stdout], [], [], 90)
    if not r:
        raise RuntimeError("server did not print READY within 90 s")
    line = p.stdout.readline()
    if not line.startswith("READY "):
        raise RuntimeError(f"unexpected server output: {line!r} {p.stderr.read() if p.poll() is not None else ''}")
    info = json.loads(line[6:])
    return p, info


def proc_cpu_s(pid: int) -> float:
    try:
        f = open(f"/proc/{pid}/stat").read().rsplit(")", 1)[1].split()
        return (int(f[11]) + int(f[12])) / os.sysconf("SC_CLK_TCK")
    except OSError:
        return float("nan")


def stop_server(p):
    if p.poll() is None:
        p.terminate()
        try:
            p.wait(5)
        except subprocess.TimeoutExpired:
            p.kill()
            p.wait()


# --------------------------------------------------------------------------
# raw data
# --------------------------------------------------------------------------
def save_raw(path: str, raw: dict) -> str:
    """gzip of: magic 'RSAORC1\\n', u32 n_rounds, u32 n_cells, then
    n_cells x (u8 len + utf8 'server/class'), then per round: n_cells x i32
    (round-trip ns, -1 = failure), n_cells x u8 response byte, n_cells x u8
    (position of each cell in that round's visiting order).  RSAORC2 (item 7) appends, per round, n_cells x i32
    server-side handler ns and n_cells x i32 server-side spin ns (-1 = not recorded)."""
    n, k = raw["n"], len(raw["cells"])
    names = ["/".join(c) for c in raw["cells"]]
    v2 = "srv_handler_ns" in raw  # item 7: RSAORC2 = RSAORC1 + per round k x i32 server handler ns + k x i32 spin ns
    with gzip.open(path, "wb", compresslevel=6) as g:
        g.write((b"RSAORC2\n" if v2 else b"RSAORC1\n") + struct.pack("<II", n, k))
        for nm in names:
            b = nm.encode()
            g.write(bytes([len(b)]) + b)
        for r in range(n):
            g.write(struct.pack(f"<{k}i", *raw["times_ns"][r]))
            g.write(bytes(v & 0xFF for v in raw["resp"][r]))
            pos = [0] * k
            for p_, ci in enumerate(raw["orders"][r]):
                pos[ci] = p_
            g.write(bytes(pos))
            if v2:
                g.write(struct.pack(f"<{k}i", *raw["srv_handler_ns"][r]))
                g.write(struct.pack(f"<{k}i", *raw["srv_spin_ns"][r]))
    return hashlib.sha256(open(path, "rb").read()).hexdigest()


# --------------------------------------------------------------------------
# one run
# --------------------------------------------------------------------------
def run_one(arm: str, stage: str, rep: int, n: int, manifest: dict, outdir: str, key_seed: int, log,
            primary: bool = False):
    procs, infos, servers = [], {}, {}
    try:
        if arm == "leaky":
            specs = [("leaky", "leaky", 0)]
        elif arm == "correct":
            specs = [("A", "correct", 0), ("B", "correct", 0)]
        else:
            specs = [("planted", "planted", int(arm[len("planted"):]))]
        for name, mode, d in specs:
            p, info = start_server(mode, key_seed, d)
            procs.append((name, p))
            infos[name] = info
            servers[name] = ("127.0.0.1", info["port"])
        cpu0 = {nm: proc_cpu_s(p.pid) for nm, p in procs}
        arm_id = f"{arm}_{stage}"
        t0 = time.perf_counter()
        last = [0.0]

        def prog(i, tot):
            if time.time() - last[0] > 60:
                last[0] = time.time()
                log(f"  {arm_id} rep{rep}: {i}/{tot} rounds")

        raw = det.collect(servers, n, manifest, arm_id, arm, rep, warmup_rounds=manifest["panel"]["warmup_rounds"],
                          progress=prog)
        wall = time.perf_counter() - t0
        server_cpu = {nm: proc_cpu_s(p.pid) - cpu0[nm] for nm, p in procs}
        expected = None
        if arm.startswith("planted"):
            expected = lambda a, b: (a in DELAYED) != (b in DELAYED)  # noqa: E731
        ana = det.analyze(raw, expected, primary=primary)
        path = os.path.join(outdir, "raw", f"{arm_id}_rep{rep}.bin.gz")
        sha = save_raw(path, raw)
        return {
            "arm": arm, "stage": stage, "rep": rep, "n_per_class": n, "servers": infos,
            "wall_s": wall, "wall_s_per_server": wall / len(procs), "client_cpu_s": raw["client_cpu_s"],
            "server_cpu_s": server_cpu, "failures": raw["failures"], "analysis": ana,
            "raw_file": os.path.relpath(path, outdir), "raw_sha256": sha,
            "raw_bytes": os.path.getsize(path),
            "queries_total": n * len(raw["cells"]),
        }
    finally:
        for _, p in procs:
            stop_server(p)


# --------------------------------------------------------------------------
# hypothesis summaries
# --------------------------------------------------------------------------
def planted_summary(run: dict) -> dict:
    ana = run["analysis"]["servers"]["planted"]
    cells = run["analysis"]["cells"]
    d = int(run["arm"][len("planted"):])
    exp = [p for p in ana["pairs"] if p["expected_flag"]]
    same = [p for p in ana["pairs"] if not p["expected_flag"]]
    n = run["n_per_class"]
    sigma = sorted(v["robust_sigma_ns"] for k, v in cells.items() if k.endswith("/valid"))[0]
    mean_delta = sum(abs(p["median_diff_ns"]) for p in exp) / len(exp)
    mean_z = sum(abs(p["z"]) for p in exp) / len(exp)
    # signed realised shift: median(bad-padding-path class) - median(valid-path class), over the 12 expected pairs
    signed = [p["median_diff_ns"] if p["a"].split("/")[1] in DELAYED else -p["median_diff_ns"] for p in exp]
    signed_z = [p["z"] if p["a"].split("/")[1] in DELAYED else -p["z"] for p in exp]
    z_pred = (mean_delta / (2 * (3.141592653589793 ** 0.5) * sigma)) * (6 * n) ** 0.5
    return {
        "D_us": d, "stage": run["stage"], "rep": run["rep"], "n_per_class": n,
        "verdict": ana["verdict"], "n_flagged_pairs": ana["n_flagged"],
        "expected_differ_flagged": f"{sum(p['flagged'] for p in exp)}/{len(exp)}",
        "expected_differ_flagged_n": sum(p["flagged"] for p in exp), "expected_differ_n": len(exp),
        "expected_same_flagged": f"{sum(p['flagged'] for p in same)}/{len(same)}",
        "expected_same_flagged_n": sum(p["flagged"] for p in same), "expected_same_n": len(same),
        "flagged_with_expected_pair": any(p["flagged"] for p in exp),
        "friedman_p": ana["friedman"]["p"], "friedman_log10_p": ana["friedman"]["log10_p"],
        "mean_abs_median_diff_ns_expected_pairs": mean_delta,
        "mean_signed_median_diff_ns_expected_pairs": sum(signed) / len(signed),
        "mean_abs_z_expected_pairs": mean_z,
        "mean_signed_z_expected_pairs": sum(signed_z) / len(signed_z),
        "max_abs_z_expected_pairs": max(abs(p["z"]) for p in exp),
        "max_abs_z_expected_same_pairs": max(abs(p["z"]) for p in same),
        "valid_robust_sigma_ns": sigma,
        "predicted_z_from_mean_delta_normal_noise": z_pred,
        "observed_over_predicted_z": mean_z / z_pred if z_pred else None,
        "predicted_mde_ns_50pct_power": det.predicted_mde_ns(sigma, n, 21),
        "predicted_mde_ns_80pct_power": det.predicted_mde_ns(sigma, n, 21, 0.8416),
    }


def aa_summary(runs: list) -> dict:
    """A/A false-positive floor over every correct-arm run (cross-server same-class pairs)."""
    rows = []
    for r in runs:
        if r["arm"] != "correct":
            continue
        for p in r["analysis"]["cross_server"]["pairs"]:
            rows.append({"stage": r["stage"], "rep": r["rep"], "class": p["a"].split("/")[1], "p": p["p"],
                         "p_adj": p["p_adj"], "flagged": p["flagged"], "median_diff_ns": p["median_diff_ns"],
                         "log10_p": p["log10_p"]})
    n = len(rows)
    return {
        "n_pairs": n,
        "flagged_after_bonferroni": sum(r["flagged"] for r in rows),
        "raw_p_lt_0.05": sum(r["p"] < 0.05 for r in rows),
        "raw_p_lt_0.001": sum(r["p"] < 0.001 for r in rows),
        "expected_under_null": {"raw_p_lt_0.05": 0.05 * n, "raw_p_lt_0.001": 0.001 * n, "flagged_after_bonferroni": 0.001 * n / 7},
        "max_abs_median_diff_ns": max((abs(r["median_diff_ns"]) for r in rows), default=None),
        "pairs": rows,
    }


def h2_summary(runs: list) -> dict:
    """H2 as preregistered targets rustls 0.23.x and Go crypto/rsa with a rustls A/A pair.  None of them was built
    or run, so the outcome is `not_tested`.  The cryptography/OpenSSL arm that WAS run is reported as a separate
    observation (substitute_observation); it does not decide H2."""
    per = []
    for r in runs:
        if r["arm"] != "correct":
            continue
        a = r["analysis"]
        per.append({
            "stage": r["stage"], "rep": r["rep"], "n_per_class": r["n_per_class"],
            "A_verdict": a["servers"]["A"]["verdict"], "A_flagged": a["servers"]["A"]["n_flagged"],
            "A_friedman_p": a["servers"]["A"]["friedman"]["p"],
            "B_verdict": a["servers"]["B"]["verdict"], "B_flagged": a["servers"]["B"]["n_flagged"],
            "B_friedman_p": a["servers"]["B"]["friedman"]["p"],
            "AA_verdict": a["cross_server"]["verdict"], "AA_flagged": a["cross_server"]["n_flagged"],
            "resp_codes": sorted({k for c in a["cells"].values() for k in c["resp_codes"]}),
        })
    big = [p for p in per if p["n_per_class"] >= 100000]
    fried_small = [p for p in big if p["A_friedman_p"] < det.ALPHA or p["B_friedman_p"] < det.ALPHA]
    return {
        "runs": per, "reached_card_n_1e5": bool(big),
        "outcome": "not_tested",
        "outcome_text": ("the card's targets (rustls 0.23.x, Go crypto/rsa, and an A/A pair of rustls servers) were not "
                         "built or run"),
        "targets_run": [],
        "substitute_observation": {
            "server": "cryptography 50.0.1 with bundled OpenSSL 4.0.2 (implicit rejection), loopback, one shared container",
            "separate_from_H2": True,
            "pairwise_result": ("no class pair distinguishable (adjusted p < 0.001) on A, B or A/A in any run"
                                if per and not any(p["A_flagged"] or p["B_flagged"] or p["AA_flagged"] for p in per)
                                else "at least one class pair distinguishable in some run"),
            "friedman_below_alpha_at_card_n": bool(fried_small),
            "friedman_p_at_card_n": [{"A": p["A_friedman_p"], "B": p["B_friedman_p"]} for p in big],
            "status": "unresolved: pairwise null, Friedman p < 0.001 on both servers at n = 1e5; not a finding "
                      "and not a negative-control pass; needs fresh seeds and a replicate",
        },
        "caveat": "not the card's targets; the OpenSSL observation does not stand in for H2",
    }


def h3_summary(runs: list) -> dict:
    rows = [planted_summary(r) for r in runs if r["arm"].startswith("planted")]
    rows.sort(key=lambda r: (r["stage"], -r["D_us"], r["rep"]))
    res = {}
    for stage in ("n1", "n2"):
        sel = [r for r in rows if r["stage"] == stage]
        if not sel:
            continue
        ds = sorted({r["D_us"] for r in sel})
        by_d = {}
        for d in ds:
            rr = [r for r in sel if r["D_us"] == d]
            by_d[d] = {
                "reps": [r["rep"] for r in rr],
                "expected_differ_flagged": sum(r["expected_differ_flagged_n"] for r in rr),
                "expected_differ_pairs": sum(r["expected_differ_n"] for r in rr),
                "expected_same_flagged": sum(r["expected_same_flagged_n"] for r in rr),
                "expected_same_pairs": sum(r["expected_same_n"] for r in rr),
                "replicates_with_a_flag": sum(r["flagged_with_expected_pair"] for r in rr),
                "all_replicates_flagged": all(r["flagged_with_expected_pair"] for r in rr),
                "mean_abs_median_diff_ns": sum(r["mean_abs_median_diff_ns_expected_pairs"] for r in rr) / len(rr),
                "mean_signed_median_diff_ns": sum(r["mean_signed_median_diff_ns_expected_pairs"] for r in rr) / len(rr),
                "mean_abs_z": sum(r["mean_abs_z_expected_pairs"] for r in rr) / len(rr),
                "max_abs_z_expected_differ": max(r["max_abs_z_expected_pairs"] for r in rr),
                "max_abs_z_expected_same": max(r["max_abs_z_expected_same_pairs"] for r in rr),
            }
        d0 = by_d.get(0)
        d0_pass = (d0 is not None and d0["expected_differ_flagged"] == 0)
        cand = [d for d in ds if d >= 1 and by_d[d]["all_replicates_flagged"]]
        unfl = [d for d in ds if d >= 1 and not by_d[d]["all_replicates_flagged"]]
        smallest = min(cand) if cand else None
        if d0 is None:
            bracket = "no D = 0 control arm in this stage: no nominal-D resolution can be claimed"
            smallest_claim = None
        elif not d0_pass:
            bracket = ("D = 0 control FAILED (%d of %d expected-differ pairs flagged): the planted server still has a "
                       "path asymmetry; no nominal-D resolution is claimed" % (d0["expected_differ_flagged"],
                                                                                d0["expected_differ_pairs"]))
            smallest_claim = None
        elif smallest is None:
            bracket = "no D >= 1 us was flagged in every replicate; resolution above %s us" % max(ds)
            smallest_claim = None
        else:
            below = [d for d in unfl if d < smallest]
            smallest_claim = smallest
            bracket = ("smallest D flagged in every replicate = %s us; largest smaller D not flagged in every replicate = %s us"
                       % (smallest, max(below) if below else "none run (D = 0 is the control)"))
            nonmono = [d for d in unfl if d > smallest]
            if nonmono:
                bracket += "; NON-MONOTONE: larger D %s not flagged in every replicate" % sorted(nonmono)
        res[stage] = {
            "n_per_class": sel[0]["n_per_class"], "D_run_us": ds, "by_D": {str(k): v for k, v in by_d.items()},
            "d0_control_present": d0 is not None, "d0_control_pass": d0_pass,
            "d0_realised_signed_shift_ns": d0["mean_signed_median_diff_ns"] if d0 else None,
            "smallest_D_flagged_us": smallest, "resolution_nominal_D_us": smallest_claim,
            "resolution_bracket": bracket,
            "realised_shift_at_smallest_flagged_ns": (by_d[smallest]["mean_signed_median_diff_ns"]
                                                      if smallest is not None else None),
            "realised_shift_minus_d0_at_smallest_flagged_ns": (
                by_d[smallest]["mean_signed_median_diff_ns"] - (d0["mean_signed_median_diff_ns"] if d0 else 0.0)
                if smallest is not None and d0 else None),
        }
    return {"by_D": rows, "resolution": res}


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
def environment() -> dict:
    import cryptography
    env = {"python": sys.version.split()[0], "platform": platform.platform(), "cryptography": cryptography.__version__,
           "cpus": os.cpu_count(), "affinity_before": sorted(os.sched_getaffinity(0))}
    try:
        for line in open("/proc/cpuinfo"):
            if line.startswith("model name"):
                env["cpu_model"] = line.split(":", 1)[1].strip()
                break
    except OSError:
        env["cpu_model"] = platform.processor()
    try:
        from cryptography.hazmat.backends.openssl.backend import backend
        env["cryptography_openssl"] = backend.openssl_version_text()
    except Exception:
        pass
    try:
        import ctypes
        lib = ctypes.CDLL("libcrypto.so.3")
        lib.OpenSSL_version.restype = ctypes.c_char_p
        env["system_libcrypto"] = lib.OpenSSL_version(0).decode()
    except Exception:
        env["system_libcrypto"] = None
    env["cpufreq_governor"] = None
    try:
        env["cpufreq_governor"] = open("/sys/devices/system/cpu/cpu0/cpufreq/scaling_governor").read().strip()
    except OSError:
        env["cpufreq_governor"] = "unavailable (no cpufreq in this container)"
    return env


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--outdir", default=DEFAULT_OUT)
    ap.add_argument("--n1", type=int, default=10000)
    ap.add_argument("--n2", type=int, default=100000)
    ap.add_argument("--no-stage2", action="store_true")
    ap.add_argument("--smoke", action="store_true", help="small n; do not use for claims")
    ap.add_argument("--base-seed", type=int, default=BASE_SEED, help="base of the stream-seed derivation")
    ap.add_argument("--only", choices=("all", "planted"), default="all",
                    help="planted: run only the planted ladder (the 2026-11-29 repair)")
    ap.add_argument("--primary", action="store_true",
                    help="include the pooled delayed-vs-not Mann-Whitney (item 7 primary test) in every analysis")
    ap.add_argument("--pairs", action="store_true",
                    help="item 7: load-matched paired planted panel (D = 0/1/3 us; 4 blocks x 3 pairs), server-side "
                         "handler timing, pooled primary test; writes seeds.json first, then run_results.json")
    ap.add_argument("--seeds-only", action="store_true", help="with --pairs: write seeds.json and stop")
    ap.add_argument("--blocks", type=int, default=4, help="with --pairs: number of blocks")
    a = ap.parse_args()
    if a.pairs:
        return pairs_main(a)
    outdir = a.outdir
    os.makedirs(os.path.join(outdir, "raw"), exist_ok=True)
    logf = open(os.path.join(outdir, "run.log"), "a")

    def log(msg):
        line = f"{time.strftime('%H:%M:%S')} {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    # 1. seeds first
    man = build_manifest(a.n1, a.n2, a.smoke, a.base_seed, a.only)
    mpath = os.path.join(outdir, "seeds.json")
    with open(mpath, "w") as f:
        json.dump(man, f, indent=1)
    log(f"wrote {mpath} ({len(man['streams'])} streams, base seed {a.base_seed}, only={a.only}) before any server start")
    # 2. use only the file
    manifest = json.load(open(mpath))
    key_seed = det.seed_for(manifest, "rsaorc/key/0")

    try:
        os.sched_setaffinity(0, {CLIENT_CPU})
        pinned = True
    except (AttributeError, OSError) as exc:
        pinned = False
        log(f"affinity not applied: {exc}")
    env = environment()
    env["client_affinity"] = sorted(os.sched_getaffinity(0))
    env["client_pinned"] = pinned
    env["server_cpu"] = SERVER_CPU
    env["loadavg_at_start"] = os.getloadavg()
    t_start = time.time()
    runs = []

    def go(arm, stage, rep, n):
        log(f"start {arm} {stage} rep{rep} n={n} loadavg {os.getloadavg()}")
        r = run_one(arm, stage, rep, n, manifest, outdir, key_seed, log, primary=a.primary)
        r["loadavg_at_end"] = os.getloadavg()
        runs.append(r)
        an = r["analysis"]
        log(f"done  {arm} {stage} rep{rep}: wall {r['wall_s']:.1f}s client cpu {r['client_cpu_s']:.1f}s "
            f"failures {r['failures']} " +
            " ".join(f"{s}:{v['verdict']}({v['n_flagged']})" for s, v in an["servers"].items()) +
            (f" A/A:{an['cross_server']['verdict']}({an['cross_server']['n_flagged']})" if an["cross_server"] else ""))
        return r

    # 3. stage 1 (v1 order for leaky/correct; planted ladder ordered by replicate, then by D, so the
    #    replicated D = 1 and D = 0 arms alternate)
    if a.only == "all":
        go("leaky", "n1", 0, a.n1)
        for rep in STAGE1_REPS["correct"]:
            go("correct", "n1", rep, a.n1)
    ladder = REQUIRED_D + CONDITIONAL_D
    todo = [(rep, i, f"planted{d}") for i, d in enumerate(ladder)
            for rep in STAGE1_REPS.get(f"planted{d}", [0])]
    for rep, _, arm in sorted(todo):
        go(arm, "n1", rep, a.n1)

    # 4. stage 2
    stage2_decisions = {}
    if not a.no_stage2:
        for arm in STAGE2_ARMS:
            if a.only == "planted" and not arm.startswith("planted"):
                continue
            s1 = [r for r in runs if r["arm"] == arm and r["stage"] == "n1" and r["rep"] == 0]
            if not s1:
                stage2_decisions[arm] = "skipped: no stage-1 run"
                continue
            per_server = s1[0]["wall_s_per_server"]
            if per_server >= 120:
                stage2_decisions[arm] = f"skipped: stage-1 wall per server {per_server:.1f} s >= 120 s"
                continue
            stage2_decisions[arm] = f"run: stage-1 wall per server {per_server:.1f} s < 120 s"
            go(arm, "n2", STAGE2_REP, a.n2)
    for arm, why in STAGE2_SKIPPED.items():
        if a.only == "planted" and not arm.startswith("planted"):
            continue
        stage2_decisions.setdefault(arm, "preregistered skip: " + why)

    # 5. results (RESULTS.md is built by make_results.py from this file and the raw data)
    aa = aa_summary(runs)
    h2 = h2_summary(runs)
    h3 = h3_summary(runs)
    res = {
        "label": LABEL, "policy": "isogeny-labs/experiment-seeds/v1", "environment": env, "base_seed": a.base_seed,
        "panel": man["panel"], "seeds_manifest": "seeds.json", "stage2_decisions": stage2_decisions,
        "runs": runs, "H1": {"outcome": "not_tested", "note": "Bleichenbacher driver not in scope for this run"},
        "H2": h2, "H3": h3, "AA_floor": aa, "total_wall_s": time.time() - t_start,
    }
    with open(os.path.join(outdir, "results.json"), "w") as f:
        json.dump(res, f, indent=1)
    log(f"wrote results.json; total wall {res['total_wall_s']:.0f}s")
    return 0


# --------------------------------------------------------------------------
# item 7: load-matched paired planted panel (--pairs)
# --------------------------------------------------------------------------
ITEM7_BASE_SEED = 20261207
ITEM7_DEFAULT_OUT = DEFAULT_OUT + "/item7"
ITEM7_PAIR_TYPES = [("D0vD0", 0, 0), ("D0vD1", 0, 1), ("D0vD3", 0, 3)]  # (type, member-0 D, member-1 D)
ITEM7_PRIMARY_RULE = (
    "PRIMARY (one test per run): pooled Mann-Whitney U of all samples of the 4 bad-padding classes (bad_header, "
    "zero_early, no_zero, short_pad) against all samples of the 3 other classes (valid, other_len, empty_msg), "
    "two-sided, alpha = 0.001, no multiplicity correction inside a run. A run is 'primary-flagged' iff p < 0.001. "
    "A D value is 'primary-flagged' iff ALL of its runs (4 at D = 1, 4 at D = 3) are primary-flagged AND the D = 0 "
    "control passes. D = 0 control passes iff 0 of the 16 D = 0 runs is primary-flagged. If the control fails, no "
    "resolution is claimed. Instrument resolution at n = 1e4 = the smallest D in {1, 3} us that is primary-flagged "
    "(an upper bound when D = 1 is flagged, since no D in (0, 1) is run).")
ITEM7_SECONDARY_RULE = (
    "SECONDARY: the 21-pair Bonferroni rule of the earlier runs, unchanged: a run is 'secondary-flagged' iff any of "
    "its 21 within-server class-pair Mann-Whitney tests has Bonferroni-adjusted p < 0.001 (the detector verdict "
    "'distinguishable'). A D value is secondary-flagged iff all of its runs are, with the same D = 0 control rule "
    "(0 of 16 secondary-flagged).")


def build_manifest_pairs(n: int, base_seed: int, blocks: int, smoke: bool) -> dict:
    import random as _random
    streams = {"rsaorc/item7/key/0": det.derive_seed(base_seed, "rsaorc/item7/key/0")}
    for b in range(blocks):
        streams[f"rsaorc/item7/schedule/{b}"] = det.derive_seed(base_seed, f"rsaorc/item7/schedule/{b}")
    runs = []
    pair_defs = []
    for b in range(blocks):
        rng = _random.Random(streams[f"rsaorc/item7/schedule/{b}"])
        order = list(ITEM7_PAIR_TYPES)
        rng.shuffle(order)  # order of the three pairs inside the block
        for ptype, d0, d1 in order:
            pid = f"b{b}_{ptype}"
            members = [d0, d1]
            pair_defs.append({"pair": pid, "block": b, "type": ptype, "members_D_us": members})
            for c in det.CLASSES:
                s_ = f"rsaorc/item7/ct/{pid}/{c}/0"
                streams[s_] = det.derive_seed(base_seed, s_)
            exec_order = [0, 1]
            rng.shuffle(exec_order)  # which member of the pair runs first
            for pos, mi in enumerate(exec_order):
                arm = f"planted{members[mi]}"
                s_ = f"rsaorc/item7/{arm}/{pid}/{mi}"
                streams[s_] = det.derive_seed(base_seed, s_)
                runs.append({"seq": len(runs), "block": b, "pair": pid, "pair_type": ptype, "member": mi,
                             "exec_pos_in_pair": pos, "arm": arm, "D_us": members[mi], "n_per_class": n})
    src = {f: hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest()
           for f in ("server.py", "detector.py", "rsaorc_stats.py", "run_panel.py")}
    return {
        "policy": "isogeny-labs/experiment-seeds/v1", "label": LABEL, "item": "item 7, RSAORC load-matched timing rerun",
        "frozen_before_any_run": True,
        "prng": "Python random.Random (Mersenne Twister MT19937), seeded with the stream seed",
        "base_seed": base_seed, "base_seed_note": "fresh: the earlier runs used 20261129 and 20261203",
        "derivation": "seed = int.from_bytes(sha256(b'isogeny-labs/experiment-seeds/v1|<base>|<stream>')[:8], 'big')",
        "stream_naming": {
            "rsaorc/item7/key/0": "throwaway 2048-bit RSA key shared by every server of every run",
            "rsaorc/item7/schedule/<block>": "block randomisation: order of the three pairs in a block and which member of "
                                              "each pair runs first (shuffles drawn from this stream, results frozen in panel.runs)",
            "rsaorc/item7/ct/<pair>/<class>/0": "ciphertext class stream, shared by both runs of a pair (paired public "
                                                 "workload: byte-identical ciphertexts in the same round order)",
            "rsaorc/item7/<arm>/<pair>/<member>": "visiting order of the 7 cells inside each round for that run "
                                                  "(member 0 = first-listed D of the pair, member 1 = second)",
        },
        "key_note": "key material is seeded and reproducible by design; throwaway, not secret; loopback only",
        "streams": streams,
        "panel": {
            "classes": det.CLASSES, "class_doc": det.CLASS_DOC, "n_per_class": n, "smoke": smoke, "blocks": blocks,
            "D_ladder_us": [0, 1, 3], "pair_types": [{"type": t, "members_D_us": [a, b]} for t, a, b in ITEM7_PAIR_TYPES],
            "delayed_classes": list(det.PRIMARY_DELAYED),
            "not_delayed_classes": [c for c in det.CLASSES if c not in det.PRIMARY_DELAYED],
            "design": "4 blocks x 3 pairs x 2 runs = 24 runs of n = 1e4 per class (7 classes); a pair = two runs with "
                      "byte-identical ciphertexts; pair types D0vD0 (A/A-style null), D0vD1, D0vD3; per block the pair "
                      "order and the member order inside each pair are randomised from the schedule stream; "
                      "D = 0 appears in 16 runs, D = 1 and D = 3 in 4 runs each",
            "pairs": pair_defs, "runs": runs,
            "primary_test": ITEM7_PRIMARY_RULE, "secondary_test": ITEM7_SECONDARY_RULE,
            "alpha": det.ALPHA, "warmup_rounds": 300, "client_cpu": CLIENT_CPU, "server_cpu": SERVER_CPU,
            "server_timing": "server.py --handler-timing: per request perf_counter_ns handler time (request fully received "
                             "to just before the response is sent: decrypt + validity + spin) and spin time, fetched with "
                             "op 'T' after the run, aligned by arrival order, stored in the raw file (RSAORC2)",
            "realised_D": "server-side realised D = median(handler_ns | delayed classes) - median(handler_ns | other "
                          "classes), minus the same quantity of the pair's D = 0 member (paired); also reported minus the "
                          "mean over all 16 D = 0 runs. Client-side realised D likewise from the pooled median difference.",
            "load_record": "per run: /proc/loadavg before and after, per-CPU busy fraction from /proc/stat over the run, "
                           "client wall and CPU, server CPU",
            "load_precondition": "1-minute load average <= 1.0 before the first run; if above, wait up to 10 minutes and record",
        },
        "source_sha256": src,
    }


def read_loadavg() -> str:
    try:
        return open("/proc/loadavg").read().strip()
    except OSError:
        return ""


def read_cpu_stat() -> dict:
    """{cpuN: (busy_jiffies, total_jiffies)} from /proc/stat."""
    out = {}
    try:
        for line in open("/proc/stat"):
            if line.startswith("cpu") and line[3].isdigit():
                f = line.split()
                v = [int(x) for x in f[1:]]
                idle = v[3] + (v[4] if len(v) > 4 else 0)
                out[f[0]] = (sum(v) - idle, sum(v))
    except OSError:
        pass
    return out


def cpu_busy_fraction(a: dict, b: dict) -> dict:
    return {k: ((b[k][0] - a[k][0]) / (b[k][1] - a[k][1]) if b[k][1] > a[k][1] else None) for k in a if k in b}


def run_pair_member(run: dict, manifest: dict, outdir: str, key_seed: int, log, n: int) -> dict:
    pid, mi, d, arm = run["pair"], run["member"], run["D_us"], run["arm"]
    run_id = f"{run['seq']:02d}_{arm}_{pid}_m{mi}"
    la0, cs0, t_wall0 = read_loadavg(), read_cpu_stat(), time.time()
    log(f"start {run_id} n={n} loadavg {la0}")
    p, info = start_server("planted", key_seed, d, handler_timing=True)
    try:
        cpu0 = proc_cpu_s(p.pid)
        t0 = time.perf_counter()
        last = [0.0]

        def prog(i, tot):
            if time.time() - last[0] > 60:
                last[0] = time.time()
                log(f"  {run_id}: {i}/{tot} rounds")

        raw = det.collect({"planted": ("127.0.0.1", info["port"])}, n, manifest, f"{arm}_{pid}_m{mi}",
                          f"item7/ct/{pid}", 0, warmup_rounds=manifest["panel"]["warmup_rounds"], progress=prog,
                          class_stream_fmt="rsaorc/{class_group}/{c}/{rep}",
                          order_stream=f"rsaorc/item7/{arm}/{pid}/{mi}", server_timing=True)
        wall = time.perf_counter() - t0
        server_cpu = proc_cpu_s(p.pid) - cpu0
    finally:
        stop_server(p)
    la1, cs1 = read_loadavg(), read_cpu_stat()
    expected = lambda a, b: (a in DELAYED) != (b in DELAYED)  # noqa: E731
    ana = det.analyze(raw, expected, primary=True)
    path = os.path.join(outdir, "raw", f"{run_id}.bin.gz")
    sha = save_raw(path, raw)
    sv = ana["servers"]["planted"]
    rec = {
        **run, "run_id": run_id, "servers": {"planted": info}, "wall_s": wall, "client_cpu_s": raw["client_cpu_s"],
        "server_cpu_s": server_cpu, "failures": raw["failures"],
        "loadavg_before": la0, "loadavg_after": la1, "cpu_busy_fraction_over_run": cpu_busy_fraction(cs0, cs1),
        "started_unix": t_wall0, "ended_unix": time.time(),
        "srv_timing_status": raw.get("srv_timing_status"),
        "pooled": sv["pooled"], "server_timing": sv.get("server_timing"),
        "secondary_verdict": sv["verdict"], "secondary_n_flagged": sv["n_flagged"],
        "friedman_p": sv["friedman"]["p"], "expected_differ_flagged": sv["expected_differ_flagged"],
        "expected_same_flagged": sv["expected_same_flagged"],
        "analysis": ana, "raw_file": os.path.relpath(path, outdir), "raw_sha256": sha,
        "raw_bytes": os.path.getsize(path), "queries_total": n * len(raw["cells"]),
    }
    log(f"done  {run_id}: wall {wall:.1f}s client cpu {raw['client_cpu_s']:.1f}s server cpu {server_cpu:.1f}s "
        f"failures {raw['failures']} pooled z {sv['pooled']['z']:.2f} p {sv['pooled']['p']:.2e} "
        f"flag {sv['pooled']['flagged']} secondary {sv['verdict']}({sv['n_flagged']}) loadavg {la1}")
    return rec


def pairs_main(a) -> int:
    outdir = a.outdir if a.outdir != DEFAULT_OUT else ITEM7_DEFAULT_OUT
    base = a.base_seed if a.base_seed != BASE_SEED else ITEM7_BASE_SEED
    os.makedirs(os.path.join(outdir, "raw"), exist_ok=True)
    logf = open(os.path.join(outdir, "run.log"), "a")

    def log(msg):
        line = f"{time.strftime('%H:%M:%S')} {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    man = build_manifest_pairs(a.n1, base, a.blocks, a.smoke)
    mpath = os.path.join(outdir, "seeds.json")
    if os.path.exists(mpath) and not a.seeds_only:
        old = json.load(open(mpath))
        # a run must use the manifest frozen earlier; refuse if it would differ in anything but source hashes
        for k in ("streams", "panel", "base_seed"):
            if old.get(k) != man.get(k):
                raise SystemExit(f"seeds.json already exists and differs in {k!r}; refusing to overwrite a frozen manifest")
        if old.get("source_sha256") != man["source_sha256"]:
            raise SystemExit("seeds.json source hashes differ from the files on disk; refusing to run")
    else:
        with open(mpath, "w") as f:
            json.dump(man, f, indent=1)
        log(f"wrote {mpath} ({len(man['streams'])} streams, base seed {base}, {len(man['panel']['runs'])} runs) before any server start")
    if a.seeds_only:
        return 0
    manifest = json.load(open(mpath))
    key_seed = det.seed_for(manifest, "rsaorc/item7/key/0")
    try:
        os.sched_setaffinity(0, {CLIENT_CPU})
        pinned = True
    except (AttributeError, OSError) as exc:
        pinned = False
        log(f"affinity not applied: {exc}")
    env = environment()
    env["client_affinity"] = sorted(os.sched_getaffinity(0))
    env["client_pinned"] = pinned
    env["server_cpu"] = SERVER_CPU
    env["loadavg_at_start"] = read_loadavg()
    t_start = time.time()
    runs = []
    for run in manifest["panel"]["runs"]:
        runs.append(run_pair_member(run, manifest, outdir, key_seed, log, a.n1))
        # incremental save so an interrupted panel keeps its records
        with open(os.path.join(outdir, "run_results.partial.json"), "w") as f:
            json.dump({"label": LABEL, "runs": runs}, f)
    env["loadavg_at_end"] = read_loadavg()
    res = {"label": LABEL, "policy": "isogeny-labs/experiment-seeds/v1", "environment": env, "base_seed": base,
           "panel": manifest["panel"], "seeds_manifest": "seeds.json", "runs": runs,
           "total_wall_s": time.time() - t_start}
    with open(os.path.join(outdir, "run_results.json"), "w") as f:
        json.dump(res, f, indent=1)
    log(f"wrote run_results.json; total wall {res['total_wall_s']:.0f}s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
