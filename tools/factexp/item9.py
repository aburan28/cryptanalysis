#!/usr/bin/env python3
"""FACTEXP item 9: S3 control panel at sieve-dominated sizes (150, 180, 210 bits).

LOCAL DEVELOPMENT CHECK, not a benchmark record, [pcc:unverified].
Policy isogeny-labs/experiment-seeds/v1. seeds.json (PRNG, base seed, one logical stream per
cell, schedule, bootstrap, criteria) is written BEFORE any instance is generated or run.

Subcommands:  seeds | gen | run <arm> | analyze | plot
Arms: qs, gnfs.   Python 3 stdlib only.   Run with:  python3 -I item9.py <cmd>
"""
import hashlib, json, math, os, random, resource, subprocess, sys, time

OUT = "/home/user/cryptanalysis/research/rsa_classical_leads_20261129/factexp/item9"
CRAX = "/tmp/claude-0/-home-user/133cecb8-4534-518e-a915-a323fa08121d/scratchpad/crax_item9"  # byte copy of suite/target/release/crax
REPO = "/home/user/cryptanalysis"
BASE_SEED = 20261129
SIZES = [150, 180, 210]
REPS = 8
PASSES = [1, 2]
CAP_S = 1200            # per-run cap, 20 min
BUDGET_S = 4 * 3600     # total budget from task start
PRNG = "python random.Random (MT19937), seeded with int(sha256(f'{base}:{stream}')[:16], 16)"
LABEL = "local development check, not a benchmark record, [pcc:unverified]"


def derive(stream, base=BASE_SEED):
    return int(hashlib.sha256(f"{base}:{stream}".encode()).hexdigest()[:16], 16)


def is_prime(n, rng):
    if n < 2:
        return False
    small = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]
    for p in small:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small + [rng.randrange(2, n - 1) for _ in range(8)]:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def rand_prime(bits, rng):
    while True:
        c = rng.getrandbits(bits) | (3 << (bits - 2)) | 1  # top two bits set, odd
        if is_prime(c, rng):
            return c


def stream(bits, rep):
    return f"factexp/item9/{bits}/{rep}"


def local_slope_L12(bits):
    """d/d(bits) log2 L_N[1/2,1] = (lnln N + 1) / (2 sqrt(ln N lnln N))."""
    lnN = bits * math.log(2)
    ll = math.log(lnN)
    return (ll + 1) / (2 * math.sqrt(lnN * ll))


def local_slope_L13(bits, c=(64 / 9) ** (1 / 3)):
    """d/d(bits) log2 L_N[1/3,c] = c * (1/3) (lnN)^(-2/3) (lnln N)^(1/3) * (1 + 1/lnln N * 2... ) exact derivative:
    ln L = c (lnN)^(1/3) (lnln N)^(2/3);  d/dlnN = c/3 (lnN)^(-2/3) (lnln N)^(2/3) + c (2/3)(lnN)^(-2/3)(lnln N)^(-1/3)."""
    lnN = bits * math.log(2)
    ll = math.log(lnN)
    return c * ((1 / 3) * lnN ** (-2 / 3) * ll ** (2 / 3) + (2 / 3) * lnN ** (-2 / 3) * ll ** (-1 / 3))


def schedule(arm_pass_seed_stream, sd):
    """Replicate-major, ABBA across sizes: rep block r (shuffled order) runs sizes ascending when the block index is even
    and descending when odd, so every size sits equally often early and late (150 180 210 | 210 180 150 | ...)."""
    reps = list(range(REPS))
    random.Random(sd["factexp/item9/schedule"]["seed"]).shuffle(reps)
    seq = []
    for k, r in enumerate(reps):
        sizes = SIZES if k % 2 == 0 else SIZES[::-1]
        seq += [(b, r) for b in sizes]
    return seq


def pass_sequence(p, sd):
    seq = schedule(None, sd)
    return seq if p == 1 else seq[::-1]  # pass 2 = mirror of pass 1 (A/A arm)


def cmd_seeds():
    path = f"{OUT}/seeds.json"
    if os.path.exists(path):
        print("seeds.json exists; not overwritten"); return
    streams = {}
    for b in SIZES:
        for r in range(REPS):
            s = stream(b, r)
            streams[s] = {"purpose": "instance generation (two equal-size primes)", "seed": derive(s)}
            streams[s + "/qs"] = {"purpose": "crax qs --seed (same value in pass 1 and pass 2)", "seed": derive(s + "/qs")}
            streams[s + "/gnfs"] = {"purpose": "reserved: crax gnfs has no --seed flag, so not passed; recorded for completeness", "seed": derive(s + "/gnfs")}
    streams["factexp/item9/schedule"] = {"purpose": "replicate-block order shuffle (shared by passes; pass 2 is the mirror)", "seed": derive("factexp/item9/schedule")}
    streams["factexp/item9/bootstrap"] = {"purpose": "bootstrap resampling, 2000 resamples", "seed": derive("factexp/item9/bootstrap")}
    doc = {
        "policy": "isogeny-labs/experiment-seeds/v1", "label": LABEL, "prng": PRNG, "base_seed": BASE_SEED,
        "sizes_bits": SIZES, "replicates_per_size": REPS, "passes": PASSES,
        "pass_2_is": "A/A arm: same binary copy, same instances, same --seed, mirrored order",
        "order": "replicate-major blocks (rep order shuffled by factexp/item9/schedule); size order ascending in even blocks, descending in odd blocks (ABBA across sizes); pass 2 = reverse of pass 1",
        "arms": ["crax qs --json --threads 1 --seed <qs seed> (retry with --force if refused, refusal row retained)",
                 "crax gnfs --json --threads 1 (same retry rule; run after qs, same instances, only if time allows)"],
        "per_run_cap_s": CAP_S, "total_budget_s": BUDGET_S,
        "stop_rules": ["after a timeout at a size in an arm, the remaining cells of that size in that arm are skipped and recorded",
                       "no run is started once the total budget is exhausted; unrun cells are recorded as not_run in RESULTS.md"],
        "measurements": "wall (perf_counter), CPU user+sys (RUSAGE_CHILDREN delta), /proc/loadavg at start and end, runs serial, --threads 1",
        "verification": "factors multiplied against known p, q",
        "fit": {"model": "log2(wall s) = a + slope * bits, least squares per pass", "bootstrap": "stratified by size over replicates, 2000 resamples, stream factexp/item9/bootstrap"},
        "criteria_frozen_before_run": {
            "usable_control": "measured wall slope (per pass, pass 1 and pass 2 both) within 20 % of the L_N[1/2,1] local slope at 180 bits, i.e. 0.8*s <= slope <= 1.2*s with s = (lnlnN+1)/(2 sqrt(lnN lnlnN)) at N = 2^180",
            "reported_also": "local slopes at 150 and 210 bits, the secant over 150..210, and the L_N[1/3,(64/9)^(1/3)] local slope (supplementary, for gnfs); no threshold moved",
            "local_slope_L12_bits": {str(b): local_slope_L12(b) for b in SIZES + [120]},
            "local_slope_L13_bits": {str(b): local_slope_L13(b) for b in SIZES},
        },
        "frozen_before": "instances.json and results.jsonl", "frozen_at_unix": time.time(),
        "streams": streams}
    json.dump(doc, open(path, "w"), indent=1)
    print("wrote", path)


def load_seeds():
    return json.load(open(f"{OUT}/seeds.json"))


def cmd_gen():
    sd = load_seeds()["streams"]
    inst = []
    for b in SIZES:
        for r in range(REPS):
            s = stream(b, r)
            rng = random.Random(sd[s]["seed"])
            while True:
                p, q = rand_prime(b // 2, rng), rand_prime(b // 2, rng)
                if p != q:
                    break
            p, q = sorted((p, q))
            n = p * q
            assert n.bit_length() == b, (b, n.bit_length())
            inst.append({"stream": s, "bits": b, "rep": r, "n": str(n), "p": str(p), "q": str(q), "digits": len(str(n)),
                         "n_sha256": hashlib.sha256(str(n).encode()).hexdigest(),
                         "qs_seed": sd[s + "/qs"]["seed"]})
    json.dump(inst, open(f"{OUT}/instances.json", "w"), indent=1)
    print("wrote", len(inst), "instances")


def sha256_file(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for ch in iter(lambda: f.read(1 << 20), b""):
            h.update(ch)
    return h.hexdigest()


def git(*a):
    return subprocess.run(["git", "-C", REPO, *a], capture_output=True, text=True).stdout


def provenance():
    diff = git("diff", "HEAD", "--", "suite/src", "suite/Cargo.toml", "suite/Cargo.lock")
    return {"binary_sha256": sha256_file(CRAX), "git_head": git("rev-parse", "HEAD").strip(),
            "suite_diff_vs_head_sha256": hashlib.sha256(diff.encode()).hexdigest(), "suite_dirty": bool(diff.strip())}


def cpu_children():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime, r.ru_stime


def one_attempt(arm, inst, force):
    cmd = [CRAX, arm, "--json", "--threads", "1"]
    if arm == "qs":
        cmd += ["--seed", str(inst["qs_seed"])]
    if force:
        cmd.append("--force")
    cmd.append(inst["n"])
    l0 = open("/proc/loadavg").read().split()[:3]
    t_unix = time.time()
    u0, s0 = cpu_children()
    t0 = time.perf_counter()
    status, out, err, rc = "ok", "", "", None
    try:
        cp = subprocess.run(cmd, capture_output=True, text=True, timeout=CAP_S)
        out, err, rc = cp.stdout, cp.stderr, cp.returncode
    except subprocess.TimeoutExpired:
        status = "timeout"
    wall = time.perf_counter() - t0
    u1, s1 = cpu_children()
    l1 = open("/proc/loadavg").read().split()[:3]
    return {"cmd_flags": cmd[1:-1], "force": force, "start_unix": t_unix, "wall_s": wall, "cpu_user_s": u1 - u0,
            "cpu_sys_s": s1 - s0, "cpu_s": (u1 - u0) + (s1 - s0), "loadavg_start": [float(x) for x in l0],
            "loadavg_end": [float(x) for x in l1], "rc": rc, "status": status}, out, err


def run_cell(arm, inst, p, seq, prov):
    att, out, err = one_attempt(arm, inst, False)
    rows = []
    base = {"seq": seq, "arm": arm, "pass": p, "stream": inst["stream"], "bits": inst["bits"], "rep": inst["rep"],
            "digits": inst["digits"], "method": f"crax {arm}", "qs_seed": inst["qs_seed"] if arm == "qs" else None,
            "label": LABEL, **prov}
    refused = False
    try:
        j = json.loads(out) if out.strip() else {}
    except Exception:
        j = {}
    if att["status"] == "ok" and att["rc"] != 0 and "--force" in str(j.get("error", "")):
        refused = True
        rows.append({**base, **att, "status": "refused", "refusal": j.get("error"), "verified_by_multiplication": False})
        att, out, err = one_attempt(arm, inst, True)
        try:
            j = json.loads(out) if out.strip() else {}
        except Exception:
            j = {}
    rec = {**base, **att, "force_needed": refused, "verified_by_multiplication": False}
    if att["status"] == "ok":
        try:
            rec["crax_total_seconds"] = j.get("total_seconds")
            rec["crax_verified_flag"] = j.get("verified")
            rec["crax_status"] = j.get("status")
            rec["failure"] = j.get("failure")
            f, c = j.get("factor"), j.get("cofactor")
            n = int(inst["n"])
            if f and c:
                f, c = int(f), int(c)
                ok = f * c == n and 1 < f < n and {f, c} == {int(inst["p"]), int(inst["q"])}
                rec["verified_by_multiplication"] = bool(ok)
                rec["factors"] = [str(min(f, c)), str(max(f, c))]
            if not rec["verified_by_multiplication"]:
                rec["status"] = "unverified"
                rec["stdout_head"] = out[:400]
        except Exception as ex:
            rec["status"] = "parse_error"; rec["error"] = repr(ex); rec["stdout_head"] = out[:400]
        if err.strip():
            rec["stderr_head"] = err[:300]
    rows.append(rec)
    return rows


def cmd_run(arm):
    inst = {i["stream"]: i for i in json.load(open(f"{OUT}/instances.json"))}
    sd = load_seeds()["streams"]
    clock = f"{OUT}/clock.json"
    if os.path.exists(clock):
        t_start = json.load(open(clock))["t_start_unix"]
    else:
        t_start = float(os.environ.get("ITEM9_T_START", time.time()))
        json.dump({"t_start_unix": t_start, "note": "budget clock start (task start)"}, open(clock, "w"))
    path = f"{OUT}/results.jsonl"
    done, stopped = set(), set()
    if os.path.exists(path):
        for l in open(path):
            d = json.loads(l)
            if d["status"] not in ("refused",):
                done.add((d["arm"], d["pass"], d["stream"]))
            if d["status"] == "timeout":
                stopped.add((d["arm"], d["bits"]))
    prov0 = provenance()
    print("provenance", json.dumps(prov0), flush=True)
    seq_n = 0
    with open(path, "a") as f:
        for p in PASSES:
            for (b, r) in pass_sequence(p, sd):
                s = stream(b, r)
                seq_n += 1
                if (arm, p, s) in done:
                    continue
                if (arm, b) in stopped:
                    rec = {"seq": seq_n, "arm": arm, "pass": p, "stream": s, "bits": b, "rep": r, "status": "skipped_after_timeout",
                           "label": LABEL, "verified_by_multiplication": False}
                    f.write(json.dumps(rec) + "\n"); f.flush(); continue
                if time.time() - t_start >= BUDGET_S:
                    print("total budget exhausted; stopping", flush=True); return
                prov = provenance()
                for rec in run_cell(arm, inst[s], p, seq_n, prov):
                    rec["elapsed_since_task_start_s"] = time.time() - t_start
                    f.write(json.dumps(rec) + "\n"); f.flush()
                    print(f"{seq_n:2d} {arm} p{p} {s:24s} {rec['status']:9s} wall={rec['wall_s']:.3f}s cpu={rec['cpu_s']:.3f}s "
                          f"load={rec['loadavg_start'][0]}->{rec['loadavg_end'][0]} elapsed={rec['elapsed_since_task_start_s']:.0f}s", flush=True)
                    if rec["status"] == "timeout":
                        stopped.add((arm, b))


# ---------------------------------------------------------------- analysis
def fit(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    m = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    return m, my - m * mx


def pct(v, q):
    v = sorted(v); k = (len(v) - 1) * q; lo = int(math.floor(k)); hi = int(math.ceil(k))
    return v[lo] + (v[hi] - v[lo]) * (k - lo)


def good_rows(rows, arm):
    return [r for r in rows if r["arm"] == arm and r["status"] == "ok" and r["verified_by_multiplication"]]


def cmd_analyze():
    rows = [json.loads(l) for l in open(f"{OUT}/results.jsonl")]
    sd = load_seeds()
    rng = random.Random(sd["streams"]["factexp/item9/bootstrap"]["seed"])
    res = {"label": LABEL, "local_slope_L12": {str(b): local_slope_L12(b) for b in SIZES},
           "local_slope_L12_secant_150_210": (lnL(210) - lnL(150)) / 60,
           "local_slope_L13": {str(b): local_slope_L13(b) for b in SIZES}}
    ref = local_slope_L12(180)
    res["reference_slope_L12_at_180"] = ref
    res["window_20pct"] = [0.8 * ref, 1.2 * ref]
    for arm in ("qs", "gnfs"):
        g = good_rows(rows, arm)
        if not g:
            continue
        A = {"n_rows": len([r for r in rows if r["arm"] == arm]), "n_ok_verified": len(g),
             "status_counts": count([r["status"] for r in rows if r["arm"] == arm]),
             "force_needed_rows": sum(1 for r in rows if r["arm"] == arm and r.get("force_needed")),
             "refusal_rows": sum(1 for r in rows if r["arm"] == arm and r["status"] == "refused")}
        for metric in ("wall_s", "cpu_s"):
            A[metric] = {}
            for p in PASSES:
                rr = [r for r in g if r["pass"] == p]
                sizes = [b for b in SIZES if any(r["bits"] == b for r in rr)]
                pts = {b: [(r["bits"], math.log2(max(r[metric], 1e-6))) for r in rr if r["bits"] == b] for b in sizes}
                xs = [x for b in sizes for x, _ in pts[b]]; ys = [y for b in sizes for _, y in pts[b]]
                if len(set(xs)) < 2:
                    continue
                m, c = fit(xs, ys)
                sl = []
                for _ in range(2000):
                    bx, by = [], []
                    for b in sizes:
                        for _ in range(len(pts[b])):
                            x, y = rng.choice(pts[b]); bx.append(x); by.append(y)
                    if len(set(bx)) < 2:
                        continue
                    sl.append(fit(bx, by)[0])
                ci = [pct(sl, .025), pct(sl, .975)]
                A[metric][f"pass{p}"] = {"sizes": sizes, "n_points": len(xs), "slope_log2_per_bit": m, "intercept": c, "slope_ci95": ci,
                                         "ratio_to_L12_ref": m / ref, "within_20pct_of_L12_ref": bool(0.8 * ref <= m <= 1.2 * ref),
                                         "ci_inside_20pct_window": bool(0.8 * ref <= ci[0] and ci[1] <= 1.2 * ref)}
            A[metric]["aa_ratio_pass2_over_pass1"] = {}
            for b in SIZES:
                ratios = []
                for r in range(REPS):
                    a = [x for x in g if x["pass"] == 1 and x["bits"] == b and x["rep"] == r]
                    bb = [x for x in g if x["pass"] == 2 and x["bits"] == b and x["rep"] == r]
                    if a and bb:
                        ratios.append(bb[0][metric] / a[0][metric])
                if ratios:
                    gm = math.exp(sum(math.log(x) for x in ratios) / len(ratios))
                    A[metric]["aa_ratio_pass2_over_pass1"][str(b)] = {"geomean": gm, "min": min(ratios), "max": max(ratios), "n": len(ratios)}
        tab = {}
        for b in SIZES:
            for p in PASSES:
                v = [r["wall_s"] for r in g if r["bits"] == b and r["pass"] == p]
                c = [r["cpu_s"] for r in g if r["bits"] == b and r["pass"] == p]
                if v:
                    tab[f"{b}/pass{p}"] = {"n": len(v), "wall_s": v, "cpu_s": c,
                                           "wall_geomean": math.exp(sum(math.log(max(x, 1e-6)) for x in v) / len(v)),
                                           "cpu_geomean": math.exp(sum(math.log(max(x, 1e-6)) for x in c) / len(c)),
                                           "wall_median": pct(v, .5)}
        A["per_size"] = tab
        okr = [r for r in rows if r["arm"] == arm and "wall_s" in r and r["status"] != "refused"]
        A["loadavg1_start_range"] = [min(r["loadavg_start"][0] for r in okr), max(r["loadavg_start"][0] for r in okr)]
        A["loadavg1_end_range"] = [min(r["loadavg_end"][0] for r in okr), max(r["loadavg_end"][0] for r in okr)]
        A["cpu_over_wall_range"] = [min(r["cpu_s"] / r["wall_s"] for r in okr), max(r["cpu_s"] / r["wall_s"] for r in okr)]
        A["binary_sha256_set"] = sorted({r["binary_sha256"] for r in rows if r["arm"] == arm and "binary_sha256" in r})
        A["git_head_set"] = sorted({r["git_head"] for r in rows if r["arm"] == arm and "git_head" in r})
        A["suite_diff_sha256_set"] = sorted({r["suite_diff_vs_head_sha256"] for r in rows if r["arm"] == arm and "suite_diff_vs_head_sha256" in r})
        res[arm] = A
    json.dump(res, open(f"{OUT}/analysis.json", "w"), indent=1)
    print(json.dumps(res, indent=1))
    cmd_plot(rows)


def lnL(bits):
    lnN = bits * math.log(2)
    return math.sqrt(lnN * math.log(lnN)) / math.log(2)  # log2 L_N[1/2,1] without o(1)


def count(v):
    d = {}
    for x in v:
        d[x] = d.get(x, 0) + 1
    return d


def cmd_plot(rows=None):
    if rows is None:
        rows = [json.loads(l) for l in open(f"{OUT}/results.jsonl")]
    res = json.load(open(f"{OUT}/analysis.json"))
    arms = [a for a in ("qs", "gnfs") if a in res]
    W, H, L, R, T, Bm = 700, 470, 70, 20, 52, 55
    pts = [(r["bits"], math.log2(max(r["wall_s"], 1e-6)), r["arm"], r["pass"]) for a in arms for r in good_rows(rows, a)]
    ymin = math.floor(min(p[1] for p in pts)) - 1; ymax = math.ceil(max(p[1] for p in pts)) + 1
    xmin, xmax = 140, 220
    X = lambda x: L + (x - xmin) / (xmax - xmin) * (W - L - R)
    Y = lambda y: T + (ymax - y) / (ymax - ymin) * (H - T - Bm)
    s = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="sans-serif" font-size="12">',
         f'<rect width="{W}" height="{H}" fill="white"/>',
         f'<text x="{W/2}" y="20" text-anchor="middle" font-size="14">FACTEXP item 9: log2 wall seconds vs bits (150, 180, 210)</text>',
         f'<text x="{W/2}" y="36" text-anchor="middle" font-size="10" fill="#555">{LABEL}</text>']
    for y in range(ymin, ymax + 1):
        s.append(f'<line x1="{L}" x2="{W-R}" y1="{Y(y)}" y2="{Y(y)}" stroke="#ddd"/><text x="{L-6}" y="{Y(y)+4}" text-anchor="end">{y}</text>')
    for x in SIZES:
        s.append(f'<line x1="{X(x)}" x2="{X(x)}" y1="{T}" y2="{H-Bm}" stroke="#eee"/><text x="{X(x)}" y="{H-Bm+16}" text-anchor="middle">{x}</text>')
    s.append(f'<rect x="{L}" y="{T}" width="{W-L-R}" height="{H-T-Bm}" fill="none" stroke="#333"/>')
    s.append(f'<text x="{W/2}" y="{H-12}" text-anchor="middle">semiprime size (bits)</text>')
    s.append(f'<text x="16" y="{(T+H-Bm)/2}" transform="rotate(-90 16 {(T+H-Bm)/2})" text-anchor="middle">log2 wall time (s)</text>')
    col = {("qs", 1): "#1f77b4", ("qs", 2): "#6baed6", ("gnfs", 1): "#d95f02", ("gnfs", 2): "#fdae6b"}
    dx = {("qs", 1): -6, ("qs", 2): -2, ("gnfs", 1): 2, ("gnfs", 2): 6}
    ly = T + 14
    for arm in arms:
        for p in PASSES:
            ap = [(x, y) for x, y, a, pp in pts if a == arm and pp == p]
            if len({x for x, _ in ap}) < 2:
                continue
            m, c = fit([q[0] for q in ap], [q[1] for q in ap])
            k = (arm, p)
            s.append(f'<line x1="{X(xmin)}" y1="{Y(m*xmin+c)}" x2="{X(xmax)}" y2="{Y(m*xmax+c)}" stroke="{col[k]}" stroke-dasharray="5,3"/>')
            for x, y in ap:
                s.append(f'<circle cx="{X(x)+dx[k]}" cy="{Y(y)}" r="3" fill="{col[k]}" fill-opacity="0.85"/>')
            s.append(f'<circle cx="{L+12}" cy="{ly}" r="4" fill="{col[k]}"/><text x="{L+20}" y="{ly+4}">crax {arm} pass {p}: slope {m:.4f} log2(s)/bit</text>')
            ly += 15
    # L[1/2,1] reference line through the geomean of the first arm's pass-1 midpoint
    a0 = arms[0]
    mid = [y for x, y, a, pp in pts if a == a0 and x == 180]
    if mid:
        y180 = sum(mid) / len(mid)
        ref = local_slope_L12(180)
        s.append(f'<line x1="{X(xmin)}" y1="{Y(y180+ref*(xmin-180))}" x2="{X(xmax)}" y2="{Y(y180+ref*(xmax-180))}" stroke="#333" stroke-dasharray="1,3"/>')
        s.append(f'<text x="{W-R-4}" y="{H-Bm-8}" text-anchor="end" fill="#333">dotted: L[1/2,1] local slope {ref:.4f} (anchored at {a0} 180-bit mean)</text>')
    s.append('</svg>')
    open(f"{OUT}/plot.svg", "w").write("\n".join(s))
    print("wrote plot.svg")


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "run":
        cmd_run(sys.argv[2])
    else:
        {"seeds": cmd_seeds, "gen": cmd_gen, "analyze": cmd_analyze, "plot": cmd_plot}[c]()
