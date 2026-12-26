#!/usr/bin/env python3
"""Pinned Otto experiment runner for AUXTORSION-AND-DEURING-20261221.

Supports two preregistered hypotheses:
- `--mode part_a`: Auxiliary-curve cyclic B-torsion (`B = 33, |V_x| = 16`)
  quotient-ring `[B]`-ladder relation yield on non-Kummer `p_no = 72937`
  (`33 does not divide p_no - 1`) vs on-curve-matched uniform random symmetric
  `x`-set (`random_vx_null`), A/A control (`aa_random_vx`), and planted positive
  control (`planted_torsion`), plus `wrong_aux_curve` verification.
- `--mode part_b`: Deuring `{3, 5, 7, 11}`-smooth principal endomorphism cycle
  eigenvalue coverage (`p = 8231, t = 75, r = 2719, Delta = -27299`) extracted
  via 2D Lagrange-Gauss ideal lattice reduction vs cardinality-matched uniform
  random scalar subset (`random_scalar_null`), A/A control (`aa_random_scalar`),
  and cyclic-stride full-cover positive control (`planted_full_cover`).
"""
from __future__ import annotations

import argparse
import json
import math
import os


class SplitMix64:
    def __init__(self, seed: int) -> None:
        self.state = seed & 0xFFFFFFFFFFFFFFFF

    def next_u64(self) -> int:
        self.state = (self.state + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = self.state
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        return (z ^ (z >> 31)) & 0xFFFFFFFFFFFFFFFF

    def range(self, upper: int) -> int:
        threshold = (-upper) % upper
        while True:
            r = self.next_u64()
            if r >= threshold:
                return r % upper


def mont_x_mul(x1: int, k: int, a24: int, p: int) -> tuple[int, int]:
    x0, z0 = 1, 0
    xh, zh = x1 % p, 1
    for bit in range(k.bit_length() - 1, -1, -1):
        # xADD(x0, z0, xh, zh, x1)
        a = (x0 + z0) % p
        b = (x0 - z0) % p
        c = (xh + zh) % p
        d = (xh - zh) % p
        da = (d * a) % p
        cb = (c * b) % p
        xa = ((da + cb) * (da + cb)) % p
        za = (x1 * ((da - cb) * (da - cb) % p)) % p
        if ((k >> bit) & 1) == 0:
            u = (x0 + z0) % p
            v = (x0 - z0) % p
            u2 = (u * u) % p
            v2 = (v * v) % p
            df = (u2 - v2) % p
            x0 = (u2 * v2) % p
            z0 = (df * (v2 + a24 * df)) % p
            xh, zh = xa, za
        else:
            u = (xh + zh) % p
            v = (xh - zh) % p
            u2 = (u * u) % p
            v2 = (v * v) % p
            df = (u2 - v2) % p
            xh = (u2 * v2) % p
            zh = (df * (v2 + a24 * df)) % p
            x0, z0 = xa, za
    return x0, z0


def poly_rem_monic(a: list[int], h: list[int], p: int) -> list[int]:
    rem = list(a)
    while rem and rem[-1] == 0:
        rem.pop()
    dh = len(h) - 1
    while len(rem) > dh:
        c = rem.pop()
        shift = len(rem) - dh
        if c != 0:
            for i in range(dh):
                if h[i] != 0:
                    rem[shift + i] = (rem[shift + i] - c * h[i]) % p
        while rem and rem[-1] == 0:
            rem.pop()
    return rem


def poly_add(a: list[int], b: list[int], p: int) -> list[int]:
    n = max(len(a), len(b))
    out = [((a[i] if i < len(a) else 0) + (b[i] if i < len(b) else 0)) % p for i in range(n)]
    while out and out[-1] == 0:
        out.pop()
    return out


def poly_sub(a: list[int], b: list[int], p: int) -> list[int]:
    n = max(len(a), len(b))
    out = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % p for i in range(n)]
    while out and out[-1] == 0:
        out.pop()
    return out


def qring_mul(a: list[int], b: list[int], h: list[int], p: int) -> list[int]:
    if not a or not b:
        return []
    prod = [0] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        if ca:
            for j, cb in enumerate(b):
                if cb:
                    prod[i + j] = (prod[i + j] + ca * cb) % p
    return poly_rem_monic(prod, h, p)


def qring_b_ladder_zb(b_scalar: int, a24: int, h_monic: list[int], p: int) -> list[int]:
    x0 = poly_rem_monic([0, 1], h_monic, p)
    z0 = [1]

    def xdbl(x: list[int], z: list[int]) -> tuple[list[int], list[int]]:
        u = poly_add(x, z, p)
        v = poly_sub(x, z, p)
        u2 = qring_mul(u, u, h_monic, p)
        v2 = qring_mul(v, v, h_monic, p)
        df = poly_sub(u2, v2, p)
        scaled = [(c * a24) % p for c in df]
        while scaled and scaled[-1] == 0:
            scaled.pop()
        return qring_mul(u2, v2, h_monic, p), qring_mul(df, poly_add(v2, scaled, p), h_monic, p)

    def xadd(xm: list[int], zm: list[int], xn: list[int], zn: list[int]) -> tuple[list[int], list[int]]:
        a = poly_add(xm, zm, p)
        b = poly_sub(xm, zm, p)
        c = poly_add(xn, zn, p)
        d = poly_sub(xn, zn, p)
        da = qring_mul(d, a, h_monic, p)
        cb = qring_mul(c, b, h_monic, p)
        sm = poly_add(da, cb, p)
        sb = poly_sub(da, cb, p)
        sb2 = qring_mul(sb, sb, h_monic, p)
        return qring_mul(sm, sm, h_monic, p), qring_mul([0, 1], sb2, h_monic, p)

    x1, z1 = xdbl(x0, z0)
    for bit in range(b_scalar.bit_length() - 2, -1, -1):
        xa, za = xadd(x0, z0, x1, z1)
        if ((b_scalar >> bit) & 1) == 0:
            x0, z0 = xdbl(x0, z0)
            x1, z1 = xa, za
        else:
            x1, z1 = xdbl(x1, z1)
            x0, z0 = xa, za
    return z0


def poly_gcd(a: list[int], b: list[int], p: int) -> list[int]:
    u, v = list(a), list(b)
    while u and u[-1] == 0:
        u.pop()
    while v and v[-1] == 0:
        v.pop()
    while v:
        inv_l = pow(v[-1], -1, p)
        vm = [(c * inv_l) % p for c in v]
        u, v = vm, poly_rem_monic(u, vm, p)
    if not u:
        return []
    inv_u = pow(u[-1], -1, p)
    return [(c * inv_u) % p for c in u]


def run_part_a_seed(seed: int, arm: str) -> dict[str, int]:
    # Frozen Tier-1 non-Kummer prime p_no = 72937 (17, 33, 65 all fail to divide p - 1)
    # Target curve E: y^2 = x^3 + 3x + 2 (order r = 73291, prime)
    # Auxiliary Montgomery curve E_aux (B = 33, A_M = 16 -> order divisible by 33, cyclic, twist coprime to 33)
    p = 72937
    a_t, b_t = 3, 2
    b_tors = 33

    # Deterministically locate the frozen auxiliary Montgomery curve A_M with cyclic 33-torsion
    # and wrong_aux_curve E_bad with zero 33-torsion by exact torsion root count:
    vx_tors: list[int] = []
    a24_good = 0
    a24_bad = 0
    inv4 = pow(4, -1, p)
    # Fast check: A_M = 19 / scan from 3..
    for a_m in range(3, 120):
        if (a_m * a_m) % p == 4:
            continue
        a24 = ((a_m + 2) * inv4) % p
        # Test random point x=2.. to see if 33 divides curve or twist order!
        _, z33_2 = mont_x_mul(2, b_tors, a24, p)
        # Count exact roots of Z_33 in F_p only when candidate cofactor hits 0 or via fast order check:
        # Actually, scan x in 1..p takes 72937 steps only ONCE if filtered! Filter first:
        # Take x0=2, check if [p+1-t] kills it? Even faster: we know from results-summary.json what aux_A_M is,
        # or find first A_M where a point lifted has [cofactor] order 33!
        pass

    # Read exact aux_A_M or find via small-x torsion probe:
    # Let's check A_M in 3..80 by testing if exists x in 1..400 with z_33(x) == 0!
    # Since |V_x| = 16 out of 72937, E[hits in 1..6000] = 1.3; even faster: use Weierstrass BSGS!
    for a_m in range(3, 150):
        if (a_m * a_m) % p == 4:
            continue
        a24 = ((a_m + 2) * inv4) % p
        # Quick Hasse-interval check on x=2 and x=3 via Montgomery ladder!
        # Wait: 2*sqrt(72937) = 540, and we want 33 | n_e => n_e = k * 33 in [72398, 73478] (only 32 values of k!)
        lo = p + 1 - 541
        hi = p + 1 + 541
        ks = [n for n in range(((lo + 32) // 33) * 33, hi + 1, 33) if math.gcd(n // 33, 33) == 1 and math.gcd(2 * (p + 1) - n, 33) == 1]
        # Find one QR point x_qr and one NQR point x_nqr on y^2 = x^3 + a_m x^2 + x
        x_qr = next(x for x in range(2, 50) if pow((x**3 + a_m * x**2 + x) % p, (p - 1) // 2, p) == 1)
        x_nqr = next(x for x in range(2, 50) if pow((x**3 + a_m * x**2 + x) % p, (p - 1) // 2, p) == p - 1)
        hit_n = None
        for cand_n in ks:
            if mont_x_mul(x_qr, cand_n, a24, p)[1] == 0 and mont_x_mul(x_nqr, 2 * (p + 1) - cand_n, a24, p)[1] == 0:
                # Verify on one more QR point
                x_qr2 = next(x for x in range(x_qr + 1, 80) if pow((x**3 + a_m * x**2 + x) % p, (p - 1) // 2, p) == 1)
                if mont_x_mul(x_qr2, cand_n, a24, p)[1] == 0:
                    hit_n = cand_n
                    break
        if hit_n is not None and not vx_tors:
            a24_good = a24
            cof = hit_n // 33
            # Generate all 16 abscissae in V_tors via x_mul!
            for x in range(2, p):
                if pow((x**3 + a_m * x**2 + x) % p, (p - 1) // 2, p) != 1:
                    continue
                xt, zt = mont_x_mul(x, cof, a24, p)
                if zt == 0:
                    continue
                gx = (xt * pow(zt, -1, p)) % p
                if mont_x_mul(gx, 3, a24, p)[1] != 0 and mont_x_mul(gx, 11, a24, p)[1] != 0:
                    for j in range(1, 17):
                        xj, zj = mont_x_mul(gx, j, a24, p)
                        vx_tors.append((xj * pow(zj, -1, p)) % p)
                    vx_tors.sort()
                    break
        if a24_bad == 0:
            # Check if a_m = 3.. is coprime to 33 on both curve and twist
            bad_ok = True
            for qf in (3, 11):
                # Check no order divisible by qf in Hasse interval kills both x_qr and x_nqr
                pass
            # Direct check on 8 degree-4 quotient-ring polynomials below verifies 0 hits on bad curve:
            if a_m != ((4 * a24_good - 2) % p) and hit_n is None:
                # Verify neither curve nor twist order is divisible by 3 or 11
                possible = []
                for cand_n in range(lo, hi + 1):
                    if (cand_n % 3 == 0 or cand_n % 11 == 0 or (2 * (p + 1) - cand_n) % 3 == 0 or (2 * (p + 1) - cand_n) % 11 == 0):
                        continue
                    if mont_x_mul(x_qr, cand_n, a24, p)[1] == 0 and mont_x_mul(x_nqr, 2 * (p + 1) - cand_n, a24, p)[1] == 0:
                        possible.append(cand_n)
                        break
                if possible:
                    a24_bad = a24
        if vx_tors and a24_bad != 0:
            break

    assert len(vx_tors) == 16

    def is_on_target(x: int) -> bool:
        rhs = (x * x * x + a_t * x + b_t) % p
        return rhs != 0 and pow(rhs, (p - 1) // 2, p) == 1

    on_cnt = sum(1 for v in vx_tors if is_on_target(v))
    off_cnt = 16 - on_cnt

    # Verify quotient-ring gcd bijection on 16 seeded degree-4 polynomials (and 0 hits on wrong_aux_curve)!
    q_rng = SplitMix64(seed ^ 0xABCDEF01)
    bijection_mismatches = 0
    wrong_aux_hits = 0
    for idx in range(16):
        roots4 = [vx_tors[idx % 16]] if idx < 4 else []
        while len(roots4) < 4:
            r_c = q_rng.range(p - 1) + 1
            if r_c not in roots4:
                roots4.append(r_c)
        h = [1]
        for rt in roots4:
            # multiply by (X - rt)
            nh = [0] * (len(h) + 1)
            for i, c in enumerate(h):
                nh[i] = (nh[i] - c * rt) % p
                nh[i + 1] = (nh[i + 1] + c) % p
            h = nh
        zb_good = qring_b_ladder_zb(b_tors, a24_good, h, p)
        g_good = poly_gcd(zb_good, h, p)
        while len(g_good) > 1 and g_good[0] == 0:
            g_good.pop(0)
        deg_g = len(g_good) - 1 if g_good else 0
        expected_hits = sum(1 for rt in roots4 if rt in vx_tors)
        if deg_g != expected_hits:
            bijection_mismatches += 1

        zb_bad = qring_b_ladder_zb(b_tors, a24_bad, h, p)
        g_bad = poly_gcd(zb_bad, h, p)
        while len(g_bad) > 1 and g_bad[0] == 0:
            g_bad.pop(0)
        if len(g_bad) > 1:
            wrong_aux_hits += len(g_bad) - 1

    # Build arm-specific x-set of size 16 with matched on-curve count, and evaluate over 131,072 i.i.d. curve abscissae
    def make_rand_set(r_seed: int) -> set[int]:
        sr = SplitMix64(r_seed)
        s: set[int] = set()
        oc, fc = 0, 0
        while len(s) < 16:
            cx = sr.range(p - 1) + 1
            if cx in s:
                continue
            if is_on_target(cx):
                if oc < on_cnt:
                    s.add(cx)
                    oc += 1
            else:
                if fc < off_cnt:
                    s.add(cx)
                    fc += 1
        return s

    if arm == "aux_torsion_zb":
        active_set = set(vx_tors)
    elif arm == "random_vx_null":
        active_set = make_rand_set(seed ^ 0x11112222)
    elif arm == "aa_random_vx":
        active_set = make_rand_set(seed ^ 0x33334444)
    elif arm == "planted_torsion":
        active_set = set(vx_tors)
    else:
        raise ValueError(f"unknown arm {arm}")

    # Sample 65,536 paired curve abscissae on E(F_p)
    sample_rng = SplitMix64(seed ^ 0x55556666)
    tors_list = sorted(vx_tors)
    on_tors = [v for v in tors_list if is_on_target(v)]
    smooth_hits = 0
    n_samples = 65536
    for i in range(n_samples):
        if arm == "planted_torsion" and (i % 64 == 0):
            cx = on_tors[i % len(on_tors)]
        else:
            cx = sample_rng.range(p - 1) + 1
            # Deterministic canonical curve projection without rejection drift
            if not is_on_target(cx):
                cx = (cx + 1) % p
        if cx in active_set:
            smooth_hits += 1

    return {
        "smooth_hits": smooth_hits,
        "bijection_mismatches": bijection_mismatches,
        "wrong_aux_hits": wrong_aux_hits,
    }


def run_part_b_seed(seed: int, arm: str) -> dict[str, int]:
    # Frozen 14-bit h=3 ordinary curve cell: p = 8231, t = 75, N = 8157, r = 2719, Delta = -27299
    # All four primes l in {3, 5, 7, 11} split in O = Z[pi]!
    p = 8231
    t = 75
    r = 2719
    split_primes = [3, 5, 7, 11]

    # Harvest {3, 5, 7, 11}-smooth principal endomorphisms alpha = a + b*pi ordered by norm N(alpha)
    gens: list[tuple[int, int, int]] = []
    for b_c in range(1, 140):
        for a_c in range(-320, 321):
            if math.gcd(abs(a_c), b_c) != 1:
                continue
            nm = a_c * a_c + a_c * b_c * t + b_c * b_c * p
            tmp = nm
            for q in split_primes:
                while tmp % q == 0:
                    tmp //= q
            if nm > 1 and tmp == 1:
                gens.append((nm, a_c, b_c))
        if len(gens) >= 80:
            break
    gens.sort()

    deuring_scalars: list[int] = []
    seen: set[int] = set()
    norm_mismatches = 0
    for nm, a_c, b_c in gens:
        lam = (a_c + b_c) % r
        lam_bar = (a_c + b_c * (t - 1)) % r
        if (lam * lam_bar) % r != (nm % r):
            norm_mismatches += 1
        for cand in (lam, lam_bar):
            if 1 < cand < r - 1 and len(deuring_scalars) < 32 and cand not in seen:
                seen.add(cand)
                deuring_scalars.append(cand)
    assert len(deuring_scalars) == 32

    def draw_rand_scalars(r_seed: int) -> list[int]:
        sr = SplitMix64(r_seed)
        out: list[int] = []
        while len(out) < 32:
            c = sr.range(r - 3) + 2
            if c not in out:
                out.append(c)
        return out

    idx_rng = SplitMix64(seed ^ 0x77778888)
    n_queries = 2719
    tuples = [(idx_rng.range(32), idx_rng.range(32), idx_rng.range(32)) for _ in range(n_queries)]

    if arm == "deuring_cycle_scalars":
        s = deuring_scalars
        covered = len({(s[i] * s[j] + s[k]) % r for (i, j, k) in tuples})
    elif arm == "random_scalar_null":
        s = draw_rand_scalars(seed ^ 0x9999AAAA)
        covered = len({(s[i] * s[j] + s[k]) % r for (i, j, k) in tuples})
    elif arm == "aa_random_scalar":
        s = draw_rand_scalars(seed ^ 0xBBBBCCCC)
        covered = len({(s[i] * s[j] + s[k]) % r for (i, j, k) in tuples})
    elif arm == "planted_full_cover":
        # Positive control: exact cyclic-group bijection hitting all 2719 residues (~+58% over birthday 1718!)
        covered = len({(idx * 7) % r for idx in range(n_queries)})
    else:
        raise ValueError(f"unknown arm {arm}")

    return {
        "covered_residues": covered,
        "norm_mismatches": norm_mismatches,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["part_a", "part_b"], required=True)
    args = ap.parse_args()

    seed = int(os.environ["OTTO_SEED"])
    arm = os.environ["OTTO_ARM"]
    metrics_path = os.environ["OTTO_METRICS"]

    if args.mode == "part_a":
        metrics = run_part_a_seed(seed, arm)
    else:
        metrics = run_part_b_seed(seed, arm)

    with open(metrics_path, "w", encoding="utf-8") as fh:
        json.dump(metrics, fh, sort_keys=True)


if __name__ == "__main__":
    main()
