#!/usr/bin/env python3
"""Item 8 runner: plaintext-length discriminator for the cryptography/OpenSSL Friedman signal (RED_TEAM finding 16).

LOCAL DEVELOPMENT CHECK, not a benchmark record, [pcc:unverified].

SCOPE: one loopback server (127.0.0.1) of `server.py --mode correct` with a throwaway seeded 2048-bit key, started and
stopped by this script.  No other host, no real key.

  python3 run_item8.py --seeds-only        write seeds.json (refuses to overwrite) BEFORE any server starts
  python3 run_item8.py --run               the preregistered schedule (A B B A A B, n = 10^4 per class)
  python3 run_item8.py --run-exploratory   the exploratory n = 10^5 pair (labelled; never enters the decision)

Variants: orig = the earlier seven classes; uniform = detector.py --uniform-length (valid, other_len and empty_msg all
carry a 32-byte message; bad_header, zero_early, no_zero, short_pad untouched).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
TOOLS = "/home/user/cryptanalysis/tools/rsa_oracle"
sys.path.insert(0, TOOLS)
import detector as det  # noqa: E402
import run_panel as rp  # noqa: E402

LABEL = "local development check, not a benchmark record, [pcc:unverified]"
BASE_SEED = 20261211          # fresh: earlier runs used 20261129, 20261203, 20261207
N_PRIMARY = 10000
N_EXPLORATORY = 100000
WARMUP = 300
CLIENT_CPU, SERVER_CPU = 0, 2
VARIANTS = ("orig", "uniform")
# A = orig, B = uniform; interleaved A B B A A B.  Replicate index = order of appearance within the variant.
SCHEDULE = [("orig", 0), ("uniform", 0), ("uniform", 1), ("orig", 1), ("orig", 2), ("uniform", 2)]
EXPLORATORY = [("orig", 10), ("uniform", 10)]
EXPLORATORY_PRE_CONDITION = "run only if the primary schedule has finished and at most 25 minutes of the 45-minute budget are used"
# classes built identically in both variants share a ciphertext stream (paired public workload)
SHARED = ("valid", "bad_header", "zero_early", "no_zero", "short_pad")
VARIANT_SPECIFIC = ("other_len", "empty_msg")
SOURCES = [os.path.join(TOOLS, f) for f in ("server.py", "detector.py", "rsaorc_stats.py", "run_panel.py")] + \
          [os.path.abspath(__file__)]


class StreamFmt(str):
    """class_stream_fmt for det.collect: shared classes -> rsaorc/item8/ct/<class>/<rep>,
    variant-specific classes -> rsaorc/item8/<variant>/<class>/<rep>.  `class_group` is the variant."""

    def format(self, *args, **kw):  # noqa: A003
        return stream_for(kw["class_group"], kw["c"], kw["rep"])


def stream_for(variant: str, c: str, rep: int) -> str:
    if c in SHARED:
        return f"rsaorc/item8/ct/{c}/{rep}"
    return f"rsaorc/item8/{variant}/{c}/{rep}"


def order_stream(variant: str, rep: int) -> str:
    return f"rsaorc/item8/{variant}/order/{rep}"


def src_hashes() -> dict:
    return {os.path.basename(p): hashlib.sha256(open(p, "rb").read()).hexdigest() for p in SOURCES}


def build_manifest() -> dict:
    streams = {"rsaorc/item8/key/0": det.derive_seed(BASE_SEED, "rsaorc/item8/key/0")}
    reps = sorted({r for _, r in SCHEDULE + EXPLORATORY})
    for v, r in SCHEDULE + EXPLORATORY:
        streams[order_stream(v, r)] = det.derive_seed(BASE_SEED, order_stream(v, r))
        for c in det.CLASSES:
            s = stream_for(v, c, r)
            streams[s] = det.derive_seed(BASE_SEED, s)
    return {
        "policy": "isogeny-labs/experiment-seeds/v1", "label": LABEL,
        "item": "item 8, plaintext-length discriminator (RED_TEAM.md finding 16)",
        "frozen_before_any_run": True,
        "prng": "Python random.Random (Mersenne Twister MT19937), seeded with the stream seed",
        "base_seed": BASE_SEED,
        "base_seed_note": "fresh: earlier runs used 20261129, 20261203, 20261207",
        "derivation": "seed = int.from_bytes(sha256(b'isogeny-labs/experiment-seeds/v1|<base>|<stream>')[:8], 'big')",
        "stream_naming": {
            "rsaorc/item8/key/0": "throwaway 2048-bit RSA key shared by every run (seeded, reproducible, not secret)",
            "rsaorc/item8/ct/<class>/<rep>": "ciphertext class stream for the classes built identically in both variants "
                                              f"({', '.join(SHARED)}): the SAME stream feeds orig and uniform of replicate <rep>, "
                                              "so those five classes are byte-identical, round for round (paired public workload)",
            "rsaorc/item8/<variant>/<class>/<rep>": f"ciphertext class stream for the classes whose construction differs "
                                                    f"({', '.join(VARIANT_SPECIFIC)}); <variant> in orig, uniform",
            "rsaorc/item8/<variant>/order/<rep>": "visiting order of the 7 cells inside each round",
        },
        "streams": streams,
        "panel": {
            "classes": det.CLASSES, "class_doc": det.CLASS_DOC,
            "variants": {"orig": "classes as in all earlier runs (L_OTHER = 100, empty_msg = 0 bytes)",
                         "uniform": "detector.py --uniform-length: valid, other_len, empty_msg each carry a 32-byte message"},
            "server": "server.py --mode correct (cryptography PKCS1v15 decrypt, one constant response byte), one server, "
                      "loopback, port ephemeral",
            "n_per_class_primary": N_PRIMARY, "warmup_rounds": WARMUP,
            "client_cpu": CLIENT_CPU, "server_cpu": SERVER_CPU,
            "schedule_primary": [{"seq": i, "variant": v, "rep": r} for i, (v, r) in enumerate(SCHEDULE)],
            "schedule_note": "A = orig, B = uniform, interleaved A B B A A B; all runs strictly sequential",
            "exploratory": {"n_per_class": N_EXPLORATORY, "runs": [{"variant": v, "rep": r} for v, r in EXPLORATORY],
                            "precondition": EXPLORATORY_PRE_CONDITION, "decision_role": "none"},
            "decision_rule": "see PROTOCOL.md (frozen with this file)",
            "alpha_pairwise_after_correction": det.ALPHA,
        },
        "source_sha256": src_hashes(),
    }


def read_loadavg() -> str:
    return rp.read_loadavg()


def run_one(seq: int, variant: str, rep: int, n: int, manifest: dict, key_seed: int, log, tag: str) -> dict:
    uniform = variant == "uniform"
    run_id = f"{tag}{seq:02d}_{variant}_rep{rep}_n{n}"
    la0, cs0, t_wall0 = read_loadavg(), rp.read_cpu_stat(), time.time()
    log(f"start {run_id} loadavg {la0}")
    p, info = rp.start_server("correct", key_seed, 0, cpu=SERVER_CPU)
    try:
        cpu0 = rp.proc_cpu_s(p.pid)
        t0 = time.perf_counter()
        last = [0.0]

        def prog(i, tot):
            if time.time() - last[0] > 60:
                last[0] = time.time()
                log(f"  {run_id}: {i}/{tot} rounds")

        raw = det.collect({"correct": ("127.0.0.1", info["port"])}, n, manifest, variant, variant, rep,
                          warmup_rounds=WARMUP, progress=prog, class_stream_fmt=StreamFmt("x"),
                          order_stream=order_stream(variant, rep), uniform_length=uniform)
        wall = time.perf_counter() - t0
        server_cpu = rp.proc_cpu_s(p.pid) - cpu0
    finally:
        rp.stop_server(p)
    la1, cs1 = read_loadavg(), rp.read_cpu_stat()
    ana = det.analyze(raw)
    sv = ana["servers"]["correct"]
    path = os.path.join(HERE, "raw", f"{run_id}.bin.gz")
    sha = rp.save_raw(path, raw)
    rec = {
        "run_id": run_id, "seq": seq, "variant": variant, "rep": rep, "n_per_class": n, "uniform_length": uniform,
        "server_info": info, "wall_s": wall, "client_cpu_s": raw["client_cpu_s"], "server_cpu_s": server_cpu,
        "failures": raw["failures"], "loadavg_before": la0, "loadavg_after": la1,
        "cpu_busy_fraction_over_run": rp.cpu_busy_fraction(cs0, cs1),
        "started_unix": t_wall0, "ended_unix": time.time(),
        "friedman_p": sv["friedman"]["p"], "friedman_Q": sv["friedman"]["Q"],
        "friedman_mean_ranks": dict(zip(sv["friedman"]["classes"], sv["friedman"]["mean_ranks"])),
        "n_pairs": sv["n_pairs"], "n_flagged": sv["n_flagged"], "verdict": sv["verdict"],
        "analysis": ana, "raw_file": os.path.relpath(path, HERE), "raw_sha256": sha,
        "raw_bytes": os.path.getsize(path), "queries_total": n * len(raw["cells"]),
        "n_sha256": raw["n_sha256"],
    }
    log(f"done  {run_id}: wall {wall:.1f}s client cpu {raw['client_cpu_s']:.1f}s server cpu {server_cpu:.1f}s "
        f"failures {raw['failures']} friedman p {sv['friedman']['p']:.3e} flagged pairs {sv['n_flagged']}/{sv['n_pairs']} "
        f"loadavg {la1}")
    return rec


def main() -> int:
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--seeds-only", action="store_true")
    g.add_argument("--run", action="store_true")
    g.add_argument("--run-exploratory", action="store_true")
    a = ap.parse_args()
    seeds_path = os.path.join(HERE, "seeds.json")
    if a.seeds_only:
        if os.path.exists(seeds_path):
            raise SystemExit("seeds.json already exists; refusing to overwrite a frozen manifest")
        m = build_manifest()
        open(seeds_path, "w").write(json.dumps(m, indent=1))
        print(f"{time.strftime('%H:%M:%SZ', time.gmtime())} wrote {seeds_path} ({len(m['streams'])} streams, base seed "
              f"{BASE_SEED}) before any server start; sha256 {hashlib.sha256(open(seeds_path, 'rb').read()).hexdigest()}")
        return 0
    # run: use only what is on disk; refuse if anything drifted since freezing
    manifest = json.load(open(seeds_path))
    fresh = build_manifest()
    if json.dumps(fresh, sort_keys=True) != json.dumps(manifest, sort_keys=True):
        raise SystemExit("seeds.json on disk differs from what this runner would write (source hash or stream drift); refusing")
    os.sched_setaffinity(0, {CLIENT_CPU})
    os.makedirs(os.path.join(HERE, "raw"), exist_ok=True)
    logf = open(os.path.join(HERE, "run.log"), "a")

    def log(msg):
        line = f"{time.strftime('%H:%M:%S', time.gmtime())} {msg}"
        print(line, flush=True)
        logf.write(line + "\n")
        logf.flush()

    key_seed = manifest["streams"]["rsaorc/item8/key/0"]
    la = read_loadavg()
    log(f"preflight {time.strftime('%Y-%m-%dT%H:%M:%SZ', time.gmtime())} loadavg {la}")
    sched, n, tag, out_name = (SCHEDULE, N_PRIMARY, "", "run_results.json") if a.run else \
        (EXPLORATORY, N_EXPLORATORY, "x", "run_results_exploratory.json")
    out_path = os.path.join(HERE, out_name)
    runs = []
    t_all = time.time()
    for seq, (v, r) in enumerate(sched):
        runs.append(run_one(seq, v, r, n, manifest, key_seed, log, tag))
        json.dump({"label": LABEL, "seeds_sha256": hashlib.sha256(open(seeds_path, "rb").read()).hexdigest(),
                   "loadavg_start": la, "runs": runs, "total_wall_s": time.time() - t_all}, open(out_path, "w"))
    log(f"all done, total wall {time.time() - t_all:.1f}s, loadavg {read_loadavg()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
