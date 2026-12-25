#!/usr/bin/env python3
"""FACTEXP S3 control arm: crax qs slope on seeded semiprimes.

LOCAL DEVELOPMENT CHECK, not a benchmark record, [pcc:unverified].
Policy isogeny-labs/experiment-seeds/v1: PRNG, base seed and one logical stream
per cell are written to seeds.json BEFORE any instance is generated or run.

Subcommands:  seeds | gen | run | analyze
"""
import hashlib, json, math, os, random, resource, subprocess, sys, time

OUT = "/home/user/cryptanalysis/research/rsa_classical_leads_20261129/factexp"
CRAX = "/home/user/cryptanalysis/suite/target/release/crax"
BASE_SEED = 20261129
SIZES = [60, 80, 100, 120]
REPS = 4
CAP_S = 1200
PRNG = "python random.Random (MT19937), seeded with int(sha256(f'{base}:{stream}')[:16], 16)"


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
    bases = small + [rng.randrange(2, n - 1) for _ in range(8)]
    for a in bases:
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


def cells():
    return [(b, r) for b in SIZES for r in range(REPS)]


def cmd_seeds():
    path = f"{OUT}/seeds.json"
    if os.path.exists(path):
        print("seeds.json exists; not overwritten"); return
    streams = {}
    for b, r in cells():
        s = f"factexp/{b}/{r}"
        streams[s] = {"purpose": "instance generation", "seed": derive(s)}
        s2 = s + "/qs"
        streams[s2] = {"purpose": "crax qs --seed (same value in pass A and pass B)", "seed": derive(s2)}
    streams["factexp/schedule"] = {"purpose": "cell order shuffle for pass A (pass B is its mirror)", "seed": derive("factexp/schedule")}
    streams["factexp/bootstrap"] = {"purpose": "bootstrap resampling", "seed": derive("factexp/bootstrap")}
    doc = {"policy": "isogeny-labs/experiment-seeds/v1", "label": "local development check, not a benchmark record, [pcc:unverified]",
           "prng": PRNG, "base_seed": BASE_SEED, "sizes_bits": SIZES, "replicates": REPS,
           "frozen_before": "instances.json and results.jsonl", "frozen_at_unix": time.time(), "streams": streams}
    json.dump(doc, open(path, "w"), indent=1)
    print("wrote", path)


def load_seeds():
    return json.load(open(f"{OUT}/seeds.json"))


def cmd_gen():
    sd = load_seeds()["streams"]
    inst = []
    for b, r in cells():
        s = f"factexp/{b}/{r}"
        rng = random.Random(sd[s]["seed"])
        h = b // 2
        while True:
            p, q = rand_prime(h, rng), rand_prime(h, rng)
            if p != q:
                break
        p, q = sorted((p, q))
        n = p * q
        assert n.bit_length() == b, (b, n.bit_length())
        inst.append({"stream": s, "bits": b, "rep": r, "n": str(n), "p": str(p), "q": str(q),
                     "digits": len(str(n)), "qs_seed": sd[s + "/qs"]["seed"]})
    json.dump(inst, open(f"{OUT}/instances.json", "w"), indent=1)
    print("wrote", len(inst), "instances")


def cpu_children():
    r = resource.getrusage(resource.RUSAGE_CHILDREN)
    return r.ru_utime, r.ru_stime


def run_one(inst, arm, seq):
    l0 = open("/proc/loadavg").read().split()[0]
    u0, s0 = cpu_children()
    t0 = time.perf_counter()
    status, out, err = "ok", "", ""
    try:
        cp = subprocess.run([CRAX, "qs", "--json", "--threads", "1", "--seed", str(inst["qs_seed"]), inst["n"]],
                            capture_output=True, text=True, timeout=CAP_S)
        out, err, rc = cp.stdout, cp.stderr, cp.returncode
    except subprocess.TimeoutExpired as e:
        status, rc = "timeout", None
    wall = time.perf_counter() - t0
    u1, s1 = cpu_children()
    l1 = open("/proc/loadavg").read().split()[0]
    rec = {"seq": seq, "arm": arm, "stream": inst["stream"], "bits": inst["bits"], "rep": inst["rep"], "digits": inst["digits"],
           "method": "crax qs", "qs_seed": inst["qs_seed"], "wall_s": wall, "cpu_user_s": u1 - u0, "cpu_sys_s": s1 - s0,
           "cpu_s": (u1 - u0) + (s1 - s0), "loadavg1_before": float(l0), "loadavg1_after": float(l1),
           "rc": rc, "status": status, "verified_by_multiplication": False}
    if status == "ok":
        try:
            j = json.loads(out)
            rec["crax_total_seconds"] = j.get("total_seconds")
            rec["crax_verified_flag"] = j.get("verified")
            rec["factor_base_size"] = j.get("factor_base_size")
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
        except Exception as ex:
            rec["status"] = "parse_error"; rec["error"] = repr(ex); rec["stdout_head"] = out[:300]
        if err.strip():
            rec["stderr_head"] = err[:300]
    return rec


def cmd_run():
    inst = {i["stream"]: i for i in json.load(open(f"{OUT}/instances.json"))}
    sd = load_seeds()["streams"]
    order = [f"factexp/{b}/{r}" for b, r in cells()]
    random.Random(sd["factexp/schedule"]["seed"]).shuffle(order)
    sched = [("A", s) for s in order] + [("B", s) for s in reversed(order)]  # mirror: A1..A16 B16..B1
    path = f"{OUT}/results.jsonl"
    done = set()
    if os.path.exists(path):
        for l in open(path):
            d = json.loads(l); done.add((d["arm"], d["stream"]))
    with open(path, "a") as f:
        for seq, (arm, s) in enumerate(sched):
            if (arm, s) in done:
                continue
            rec = run_one(inst[s], arm, seq)
            f.write(json.dumps(rec) + "\n"); f.flush()
            print(f"{seq:2d} {arm} {s:16s} wall={rec['wall_s']:.3f}s cpu={rec['cpu_s']:.3f}s {rec['status']} load={rec['loadavg1_before']}", flush=True)


def cmd_floor():
    """Process-start floor: crax qs on a prime (refuses at once), 30 runs, supplementary."""
    n = "1152921504606846883"  # 2^60 - 93 style prime used only as a no-work input
    w, c = [], []
    for _ in range(30):
        u0, s0 = cpu_children(); t0 = time.perf_counter()
        subprocess.run([CRAX, "qs", "--json", "--threads", "1", n], capture_output=True, text=True)
        w.append(time.perf_counter() - t0); u1, s1 = cpu_children(); c.append(u1 - u0 + s1 - s0)
    d = {"input": n, "note": "prime, qs returns without sieving: process-start floor", "runs": 30,
         "wall_s_median": pct(w, .5), "wall_s_min": min(w), "wall_s_max": max(w), "cpu_s_median": pct(c, .5)}
    json.dump(d, open(f"{OUT}/floor.json", "w"), indent=1); print(d)


def fit(xs, ys):
    n = len(xs); mx = sum(xs) / n; my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    m = sum((x - mx) * (y - my) for x, y in zip(xs, ys)) / sxx
    return m, my - m * mx


def pct(v, q):
    v = sorted(v); k = (len(v) - 1) * q; lo = int(math.floor(k)); hi = int(math.ceil(k))
    return v[lo] + (v[hi] - v[lo]) * (k - lo)


def cmd_analyze():
    rows = [json.loads(l) for l in open(f"{OUT}/results.jsonl")]
    sd = load_seeds()["streams"]
    rng = random.Random(sd["factexp/bootstrap"]["seed"])
    good = [r for r in rows if r["status"] == "ok" and r["verified_by_multiplication"]]
    res = {"n_rows": len(rows), "n_ok_verified": len(good)}
    for metric in ("wall_s", "cpu_s"):
        res[metric] = {}
        for arm in "AB":
            rr = [r for r in good if r["arm"] == arm]
            pts = {b: [(r["bits"], math.log2(max(r[metric], 1e-6))) for r in rr if r["bits"] == b] for b in SIZES}
            xs = [x for b in SIZES for x, _ in pts[b]]; ys = [y for b in SIZES for _, y in pts[b]]
            m, c = fit(xs, ys)
            slopes, ints = [], []
            for _ in range(2000):
                bx, by = [], []
                for b in SIZES:
                    for _ in range(len(pts[b])):
                        x, y = rng.choice(pts[b]); bx.append(x); by.append(y)
                mm, cc = fit(bx, by); slopes.append(mm); ints.append(cc)
            res[metric][arm] = {"slope_log2_per_bit": m, "intercept": c, "n_points": len(xs),
                                "slope_ci95": [pct(slopes, .025), pct(slopes, .975)], "intercept_ci95": [pct(ints, .025), pct(ints, .975)],
                                "bootstrap": "stratified by size over replicates, 2000 resamples, seed stream factexp/bootstrap"}
        # A/A ratio per size (B/A on the same cell)
        res[metric]["aa_ratio_B_over_A"] = {}
        for b in SIZES:
            ratios = []
            for r in range(REPS):
                a = [x for x in good if x["arm"] == "A" and x["bits"] == b and x["rep"] == r]
                bb = [x for x in good if x["arm"] == "B" and x["bits"] == b and x["rep"] == r]
                if a and bb:
                    ratios.append(bb[0][metric] / a[0][metric])
            if ratios:
                gm = math.exp(sum(math.log(x) for x in ratios) / len(ratios))
                res[metric]["aa_ratio_B_over_A"][str(b)] = {"geomean": gm, "min": min(ratios), "max": max(ratios), "n": len(ratios)}
    # per-size table
    tab = {}
    for b in SIZES:
        for arm in "AB":
            v = [r["wall_s"] for r in good if r["bits"] == b and r["arm"] == arm]
            c = [r["cpu_s"] for r in good if r["bits"] == b and r["arm"] == arm]
            tab[f"{b}/{arm}"] = {"wall_s": v, "cpu_s": c, "wall_geomean": math.exp(sum(math.log(max(x, 1e-6)) for x in v) / len(v)) if v else None}
    res["per_size"] = tab
    loads = [r["loadavg1_before"] for r in rows]
    res["loadavg1_before_range"] = [min(loads), max(loads)] if loads else None
    res["cpu_over_wall_ratio_range"] = [min(r["cpu_s"] / r["wall_s"] for r in rows), max(r["cpu_s"] / r["wall_s"] for r in rows)]
    json.dump(res, open(f"{OUT}/analysis.json", "w"), indent=1)
    print(json.dumps(res, indent=1))
    plot(good)


def plot(good):
    W, H, L, R, T, Bm = 640, 420, 70, 20, 40, 55
    pts = [(r["bits"], math.log2(max(r["wall_s"], 1e-6)), r["arm"]) for r in good]
    ymin = math.floor(min(p[1] for p in pts)) - 1; ymax = math.ceil(max(p[1] for p in pts)) + 1
    xmin, xmax = 55, 125
    X = lambda x: L + (x - xmin) / (xmax - xmin) * (W - L - R)
    Y = lambda y: T + (ymax - y) / (ymax - ymin) * (H - T - Bm)
    s = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="sans-serif" font-size="12">',
         f'<rect width="{W}" height="{H}" fill="white"/>',
         f'<text x="{W/2}" y="20" text-anchor="middle" font-size="14">FACTEXP control arm: crax qs, log2 wall seconds vs bits</text>',
         f'<text x="{W/2}" y="34" text-anchor="middle" font-size="10" fill="#555">local development check, not a benchmark record, [pcc:unverified]</text>']
    for y in range(ymin, ymax + 1):
        s.append(f'<line x1="{L}" x2="{W-R}" y1="{Y(y)}" y2="{Y(y)}" stroke="#ddd"/><text x="{L-6}" y="{Y(y)+4}" text-anchor="end">{y}</text>')
    for x in SIZES:
        s.append(f'<line x1="{X(x)}" x2="{X(x)}" y1="{T}" y2="{H-Bm}" stroke="#eee"/><text x="{X(x)}" y="{H-Bm+16}" text-anchor="middle">{x}</text>')
    s.append(f'<rect x="{L}" y="{T}" width="{W-L-R}" height="{H-T-Bm}" fill="none" stroke="#333"/>')
    s.append(f'<text x="{W/2}" y="{H-12}" text-anchor="middle">semiprime size (bits)</text>')
    s.append(f'<text x="16" y="{(T+H-Bm)/2}" transform="rotate(-90 16 {(T+H-Bm)/2})" text-anchor="middle">log2 wall time (s)</text>')
    col = {"A": "#1f77b4", "B": "#d95f02"}
    for arm in "AB":
        ap = [(x, y) for x, y, a in pts if a == arm]
        m, c = fit([p[0] for p in ap], [p[1] for p in ap])
        s.append(f'<line x1="{X(xmin)}" y1="{Y(m*xmin+c)}" x2="{X(xmax)}" y2="{Y(m*xmax+c)}" stroke="{col[arm]}" stroke-dasharray="5,3"/>')
        for x, y in ap:
            dx = -3 if arm == "A" else 3
            s.append(f'<circle cx="{X(x)+dx}" cy="{Y(y)}" r="3.5" fill="{col[arm]}" fill-opacity="0.8"/>')
    s.append(f'<circle cx="{L+12}" cy="{T+14}" r="4" fill="{col["A"]}"/><text x="{L+20}" y="{T+18}">pass A (fit dashed)</text>')
    s.append(f'<circle cx="{L+12}" cy="{T+30}" r="4" fill="{col["B"]}"/><text x="{L+20}" y="{T+34}">pass B (A/A repeat)</text>')
    s.append('</svg>')
    open(f"{OUT}/plot.svg", "w").write("\n".join(s))


if __name__ == "__main__":
    {"seeds": cmd_seeds, "gen": cmd_gen, "run": cmd_run, "analyze": cmd_analyze, "floor": cmd_floor}[sys.argv[1]]()
