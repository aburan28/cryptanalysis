#!/usr/bin/env python3
"""Coordinate-only component gate for a squared-Cauchy six-sum pin score."""

import hashlib
import itertools
import json
import math
import resource
from pathlib import Path

HERE = Path(__file__).resolve().parent
PANEL = [(4099, 3368, 1303, 4073, 11),
         (65519, 35217, 65113, 65831, 17),
         (131071, 35095, 108302, 131009, 19),
         (524287, 45093, 323012, 524497, 24)]


class Field:
    def __init__(self, p, a, b):
        self.p, self.a_curve, self.b_curve = p, a, b
        self.c = {k: 0 for k in ("M", "S", "A", "I", "leg", "sqrt", "add", "double", "infinity", "pole")}

    def addf(self, x, y):
        self.c["A"] += 1
        return (x + y) % self.p

    def subf(self, x, y):
        self.c["A"] += 1
        return (x - y) % self.p

    def mul(self, x, y):
        self.c["M"] += 1
        return x * y % self.p

    def sq(self, x):
        self.c["S"] += 1
        return x * x % self.p

    def power(self, x, n):
        z = 1
        while n:
            if n & 1:
                z = self.mul(z, x)
            n >>= 1
            if n:
                x = self.sq(x)
        return z

    def inv(self, x):
        assert x % self.p
        self.c["I"] += 1
        return self.power(x, self.p - 2)

    def point(self, x, sign):
        rhs = self.addf(self.addf(self.mul(self.sq(x), x),
                                        self.mul(self.a_curve, x)), self.b_curve)
        if rhs == 0:
            return (x, 0) if sign == 0 else None
        self.c["leg"] += 1
        if self.power(rhs, (self.p - 1) // 2) != 1:
            return None
        self.c["sqrt"] += 1
        y = self.power(rhs, (self.p + 1) // 4)
        assert self.sq(y) == rhs
        if y % 2 != sign:
            y = self.p - y
        return x, y

    def neg(self, pt):
        return None if pt is None else (pt[0], (-pt[1]) % self.p)

    def add(self, u, v):
        if u is None:
            self.c["infinity"] += 1
            return v
        if v is None:
            self.c["infinity"] += 1
            return u
        x1, y1 = u
        x2, y2 = v
        if x1 == x2:
            if (y1 + y2) % self.p == 0:
                self.c["infinity"] += 1
                return None
            self.c["double"] += 1
            numerator = self.addf(self.mul(3, self.sq(x1)), self.a_curve)
            denominator = self.mul(2, y1)
        else:
            self.c["add"] += 1
            numerator = self.subf(y2, y1)
            denominator = self.subf(x2, x1)
        lam = self.mul(numerator, self.inv(denominator))
        x3 = self.subf(self.subf(self.sq(lam), x1), x2)
        y3 = self.subf(self.mul(lam, self.subf(x1, x3)), y1)
        return x3, y3

    def snap(self):
        return dict(self.c)


def delta(after, before):
    return {k: after[k] - before[k] for k in before}


def ops(c):
    # Inversions, Legendre tests and square roots are already expanded by power().
    return c["M"] + c["S"] + c["A"]


def digest(seed, domain, curve_i, target_i, counter, extra=b""):
    return hashlib.sha256(seed + domain + curve_i.to_bytes(2, "big")
                          + target_i.to_bytes(4, "big")
                          + counter.to_bytes(4, "big") + extra).digest()


def select_base(f, n):
    base = []
    scans = 0
    for x in range(f.p // 3):
        scans += 1
        pt = f.point(x, 0)
        if pt is not None:
            base.append(pt)
            if len(base) == n + 1:
                return base[1:], scans
    raise AssertionError("base scan exhausted")


def target(f, seed, curve_i, target_i, base_set):
    limit = (1 << 256) - ((1 << 256) % f.p)
    for counter in itertools.count():
        raw = int.from_bytes(digest(seed, b"target-x-v1", curve_i,
                                    target_i, counter), "big")
        if raw >= limit:
            continue
        x = raw % f.p
        sign = digest(seed, b"target-sign-v1", curve_i, target_i,
                      counter)[0] & 1
        pt = f.point(x, sign)
        if pt is not None and pt not in base_set:
            return pt, counter + 1


def support_map(f, base):
    support = {}
    n = len(base)

    def visit(start, depth, total, mask):
        if depth == 6:
            support[total] = support.get(total, 0) | mask
            return
        for i in range(start, n - (6 - depth) + 1):
            visit(i + 1, depth + 1, f.add(total, base[i]), mask | (1 << i))

    visit(0, 0, None, 0)
    return support


def kernel(f, base):
    n = len(base)
    out = [[0] * n for _ in range(n)]
    checked = 0
    for i in range(n):
        xi, yi = base[i]
        for j in range(i + 1, n):
            xj, yj = base[j]
            assert xi != xj
            z = f.add(base[i], base[j])
            assert z is not None
            out[i][j] = out[j][i] = z[0]
            # Independent integer arithmetic keeps the assertion outside the
            # candidate's counted Fp operations.
            lhs = ((xj - xi) ** 2 * z[0]) % f.p
            rhs = (xi * xi * xj + xi * xj * xj
                   + f.a_curve * (xi + xj) + 2 * f.b_curve - 2 * yi * yj) % f.p
            assert lhs == rhs
            checked += 1
    return out, checked


def score(f, base, K, q):
    n = len(base)
    weight = []
    for pt in base:
        denominator = f.subf(pt[0], q[0])
        if denominator:
            weight.append(f.inv(denominator))
        else:
            f.c["pole"] += 1
            weight.append(0)
    scored = []
    for i in range(n):
        s = 0
        for j in range(n):
            if i != j:
                s = f.addf(s, f.mul(K[i][j], weight[j]))
        scored.append((min(s, f.p - s), i))
    return min(scored)[1]


def random_pin(seed, curve_i, q, n):
    qb = q[0].to_bytes(8, "big") + q[1].to_bytes(8, "big")
    return min(range(n), key=lambda i: (digest(seed, b"control-rank-v1",
                                                curve_i, 0, i, qb), i))


def run_case(curve_i, panel, manifest):
    p, a, b, r, n = panel
    f = Field(p, a, b)
    base, scanned = select_base(f, n)
    K, checked = kernel(f, base)
    setup = f.snap()
    label_f = Field(p, a, b)
    support = support_map(label_f, base)
    assert all(pt is not None for pt in support)
    planted = None
    for pt in base[:6]:
        planted = label_f.add(planted, pt)
    assert support.get(planted, 0) & ((1 << 6) - 1) == ((1 << 6) - 1)
    seed = bytes.fromhex(manifest["target_seed_hex"])
    ctrl = bytes.fromhex(manifest["control_seed_hex"])
    selected_hits = control_hits = any_hits = 0
    trial_costs = []
    transcript = []
    base_set = set(base)
    for ti in range(manifest["target_indices_per_curve"]):
        before = f.snap()
        q, tries = target(f, seed, curve_i, ti, base_set)
        chosen = score(f, base, K, q)
        cost = delta(f.snap(), before)
        other = random_pin(ctrl, curve_i, q, n)
        mask = support.get(q, 0)
        any_hits += bool(mask)
        selected_hits += bool(mask & (1 << chosen))
        control_hits += bool(mask & (1 << other))
        trial_costs.append(ops(cost))
        transcript.append({"i": ti, "q": list(q), "tries": tries,
                           "chosen": chosen, "control": other,
                           "support_mask": mask, "ops": cost})
    count = len(transcript)
    p_sel = selected_hits / count
    mean_trial = sum(trial_costs) / count
    triples = math.comb(n - 1, 3)
    cold_floor = (ops(setup) + n * (mean_trial + triples * (1 - p_sel)) / p_sel
                  if selected_hits else None)
    return {"p": p, "a": a, "b": b, "r": r, "n": n,
            "base": [list(pt) for pt in base], "base_scanned": scanned,
            "kernel_identity_checks": checked, "kernel_memory_elements": n * (n - 1),
            "setup": setup, "label_work": label_f.snap(),
            "six_words": math.comb(n, 6), "six_support_size": len(support),
            "six_support_exact_probability": len(support) / r,
            "six_support_incidence_upper": math.comb(n, 6) / r,
            "natural_targets": count, "any_hits": any_hits,
            "selected_hits": selected_hits, "control_hits": control_hits,
            "selected_p_sample": p_sel, "mean_trial_fp_msa": mean_trial,
            "failed_trial_triple_probes": triples,
            "optimistic_cold_fp_floor_n_rows": cold_floor,
            "sqrt_r": math.sqrt(r), "peak_rss_bytes": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            "planted_control": list(planted), "transcript": transcript}


def main():
    manifest = json.loads((HERE / "seed_manifest.json").read_text())
    with (HERE / "results.jsonl").open("w") as output:
        for ci, panel in enumerate(PANEL):
            row = run_case(ci, panel, manifest)
            output.write(json.dumps(row, sort_keys=True) + "\n")
            print(row["r"], row["n"], row["any_hits"],
                  row["selected_hits"], row["control_hits"],
                  row["optimistic_cold_fp_floor_n_rows"])


if __name__ == "__main__":
    main()
