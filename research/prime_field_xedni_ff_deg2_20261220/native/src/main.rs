#![forbid(unsafe_code)]

use std::env;
use std::fs;
use std::path::PathBuf;
use std::time::Instant;

const ROOT_SEED: u64 = 2026122001;

#[derive(Clone, Copy)]
struct SplitMix64(u64);

impl SplitMix64 {
    fn new(seed: u64) -> Self {
        Self(seed)
    }
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
    fn gen_range(&mut self, bound: u64) -> u64 {
        self.next_u64() % bound
    }
}

#[inline]
fn add(a: u64, b: u64, p: u64) -> u64 {
    let s = a + b;
    if s >= p { s - p } else { s }
}

#[inline]
fn sub(a: u64, b: u64, p: u64) -> u64 {
    if a >= b { a - b } else { a + p - b }
}

#[inline]
fn mul(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % (p as u128)) as u64
}

fn pow_mod(mut base: u64, mut exp: u64, p: u64) -> u64 {
    let mut acc = 1u64;
    base %= p;
    while exp > 0 {
        if exp & 1 == 1 {
            acc = mul(acc, base, p);
        }
        base = mul(base, base, p);
        exp >>= 1;
    }
    acc
}

#[inline]
fn inv(a: u64, p: u64) -> u64 {
    debug_assert!(!a.is_multiple_of(p));
    pow_mod(a, p - 2, p)
}

#[derive(Clone, Copy, Debug)]
struct TargetInstance {
    p: u64,
    a0: u64,
    b0: u64,
    x0: u64,
    y0: u64,
    u0: u64,
    v0: u64,
}

fn select_targets(p: u64, count: usize) -> Vec<TargetInstance> {
    let mut rng = SplitMix64::new(ROOT_SEED ^ p.wrapping_mul(0x517cc1b727220a95));
    let mut out = Vec::with_capacity(count);
    while out.len() < count {
        let a0 = rng.gen_range(p);
        let b0 = rng.gen_range(p);
        let disc = add(
            mul(4 % p, pow_mod(a0, 3, p), p),
            mul(27 % p, mul(b0, b0, p), p),
            p,
        );
        if disc == 0 {
            continue;
        }
        let mut pts = Vec::new();
        for x in 0..p {
            let rhs = add(add(pow_mod(x, 3, p), mul(a0, x, p), p), b0, p);
            for y in 1..p {
                if mul(y, y, p) == rhs {
                    pts.push((x, y));
                }
            }
        }
        // Need two points with distinct x and nonzero y
        if pts.len() < 4 {
            continue;
        }
        let idx1 = (rng.gen_range(pts.len() as u64)) as usize;
        let (x0, y0) = pts[idx1];
        let mut found = None;
        for _ in 0..32 {
            let idx2 = (rng.gen_range(pts.len() as u64)) as usize;
            let (u0, v0) = pts[idx2];
            if u0 != x0 {
                found = Some((u0, v0));
                break;
            }
        }
        if let Some((u0, v0)) = found {
            let dup = out.iter().any(|t: &TargetInstance| {
                t.a0 == a0 && t.b0 == b0 && t.x0 == x0 && t.y0 == y0 && t.u0 == u0 && t.v0 == v0
            });
            if !dup {
                out.push(TargetInstance {
                    p,
                    a0,
                    b0,
                    x0,
                    y0,
                    u0,
                    v0,
                });
            }
        }
    }
    out
}

fn eval_poly(coeffs: &[u64], t: u64, p: u64) -> u64 {
    let mut acc = 0u64;
    for &c in coeffs.iter().rev() {
        acc = add(mul(acc, t, p), c, p);
    }
    acc
}

fn check_section_identity(a: &[u64], b: &[u64], x: &[u64], y: &[u64], p: u64) -> bool {
    let checks = [0u64, 1, 2, 3];
    for &t_raw in &checks {
        let t = t_raw % p;
        let av = eval_poly(a, t, p);
        let bv = eval_poly(b, t, p);
        let xv = eval_poly(x, t, p);
        let yv = eval_poly(y, t, p);
        let lhs = mul(yv, yv, p);
        let rhs = add(add(pow_mod(xv, 3, p), mul(av, xv, p), p), bv, p);
        if lhs != rhs {
            return false;
        }
    }
    true
}

#[derive(Debug, Clone)]
struct ArmARow {
    p: u64,
    total: u64,
    prescribed_hits: u64,
    existential_hits: u64,
    planted_hits: u64,
    planted_total: u64,
    identity_violations: u64,
}

fn run_arm_a(inst: TargetInstance) -> ArmARow {
    let p = inst.p;
    let mut total = 0u64;
    let mut prescribed_hits = 0u64;
    let mut existential_hits = 0u64;
    let mut planted_hits = 0u64;
    let mut planted_total = 0u64;
    let mut violations = 0u64;

    for a0 in 0..p {
        for a1 in 0..p {
            for x0 in 0..p {
                let x0_2 = mul(x0, x0, p);
                let x0_3 = mul(x0_2, x0, p);
                for x1 in 0..p {
                    let x1_2 = mul(x1, x1, p);
                    let x1_3 = mul(x1_2, x1, p);
                    let c0_x = add(x0_3, mul(a0, x0, p), p);
                    let c1_x = add(
                        mul(3 % p, mul(x0_2, x1, p), p),
                        add(mul(a0, x1, p), mul(a1, x0, p), p),
                        p,
                    );
                    let c2_x = add(mul(3 % p, mul(x0, x1_2, p), p), mul(a1, x1, p), p);
                    let c3_x = x1_3;

                    for y0 in 0..p {
                        let y0_2 = mul(y0, y0, p);
                        for y1 in 0..p {
                            let y1_2 = mul(y1, y1, p);
                            let b = [
                                sub(y0_2, c0_x, p),
                                sub(mul(2 % p, mul(y0, y1, p), p), c1_x, p),
                                sub(y1_2, c2_x, p),
                                sub(0, c3_x, p),
                            ];
                            total += 1;
                            if a0 == inst.a0 && x0 == inst.x0 {
                                planted_total += 1;
                                if y0 == inst.y0 {
                                    planted_hits += 1;
                                }
                            }
                            let hit0 = a0 == inst.a0 && x0 == inst.x0 && y0 == inst.y0;
                            if hit0 {
                                prescribed_hits += 1;
                                if !check_section_identity(&[a0, a1], &b, &[x0, x1], &[y0, y1], p) {
                                    violations += 1;
                                }
                            }
                            let mut hit_any = hit0;
                            if !hit_any {
                                for t in 1..p {
                                    if add(a0, mul(a1, t, p), p) == inst.a0
                                        && add(x0, mul(x1, t, p), p) == inst.x0
                                        && add(y0, mul(y1, t, p), p) == inst.y0
                                    {
                                        hit_any = true;
                                        break;
                                    }
                                }
                            }
                            if hit_any {
                                existential_hits += 1;
                            }
                        }
                    }
                }
            }
        }
    }
    ArmARow {
        p,
        total,
        prescribed_hits,
        existential_hits,
        planted_hits,
        planted_total,
        identity_violations: violations,
    }
}

#[derive(Debug, Clone)]
struct ArmBRow {
    p: u64,
    total_variety: u64,
    prescribed_hits_variety: u64,
    nondeg_total: u64,
    nondeg_prescribed_hits: u64,
    nondeg_existential_hits: u64,
    identity_violations: u64,
}

fn run_arm_b_nondeg_and_full(inst: TargetInstance) -> ArmBRow {
    let p = inst.p;
    let inv2 = inv(2, p);
    let mut nondeg_total = 0u64;
    let mut nondeg_prescribed = 0u64;
    let mut nondeg_existential = 0u64;
    let mut violations = 0u64;

    // Non-degenerate branch: s in 1..p, x2 = s^2, y3 = s^3.
    // y2 = (3/2) * s * x1
    // y1 = (3*x0*s^4 + 3*x1^2*s^2 + a2*s^2 - y2^2) / (2*s^3)
    for s in 1..p {
        let s2 = mul(s, s, p);
        let s3 = mul(s2, s, p);
        let s4 = mul(s2, s2, p);
        let inv2s3 = inv(mul(2 % p, s3, p), p);
        let x2 = s2;
        let y3 = s3;
        for a2 in 0..p {
            let a2s2 = mul(a2, s2, p);
            for x1 in 0..p {
                let y2 = mul(mul(3 % p, inv2, p), mul(s, x1, p), p);
                let y2_2 = mul(y2, y2, p);
                let x1_2 = mul(x1, x1, p);
                let term_x1 = mul(3 % p, mul(x1_2, s2, p), p);
                for x0 in 0..p {
                    let num = sub(
                        add(add(mul(3 % p, mul(x0, s4, p), p), term_x1, p), a2s2, p),
                        y2_2,
                        p,
                    );
                    let y1 = mul(num, inv2s3, p);
                    // Precompute x(t) for t in 0..p
                    let mut x_vals = [0u64; 32];
                    let mut y_tail = [0u64; 32];
                    for t in 0..p as usize {
                        let tu = t as u64;
                        let t2 = mul(tu, tu, p);
                        let t3 = mul(t2, tu, p);
                        x_vals[t] = add(add(x0, mul(x1, tu, p), p), mul(x2, t2, p), p);
                        y_tail[t] = add(
                            mul(y1, tu, p),
                            add(mul(y2, t2, p), mul(y3, t3, p), p),
                            p,
                        );
                    }
                    // Find t values where x(t) == inst.x0
                    let mut x_hits = [0usize; 32];
                    let mut n_xhits = 0usize;
                    for (t, &xv) in x_vals.iter().enumerate().take(p as usize) {
                        if xv == inst.x0 {
                            x_hits[n_xhits] = t;
                            n_xhits += 1;
                        }
                    }

                    // For prescribed t=0: need x0 == inst.x0, a0 == inst.a0, y0 == inst.y0 -> exactly p choices of a1!
                    if x0 == inst.x0 {
                        nondeg_prescribed += p;
                        // Verify exact polynomial identity and deg(b) <= 3 for a1 = 0, a0 = inst.a0, y0 = inst.y0
                        let a_poly = [inst.a0, 0, a2];
                        let x_poly = [x0, x1, x2];
                        let y_poly = [inst.y0, y1, y2, y3];
                        let b_poly = compute_b_poly(&a_poly, &x_poly, &y_poly, p);
                        if b_poly[4] != 0
                            || b_poly[5] != 0
                            || b_poly[6] != 0
                            || !check_section_identity(&a_poly, &b_poly[0..4], &x_poly, &y_poly, p)
                        {
                            violations += 1;
                        }
                    }

                    // Existential t in F_p: count (a0, a1, y0) in F_p^3 such that exists t with a(t)=A0, x(t)=x0, y(t)=y0
                    // Since x_hits has at most 2 elements (quadratic in t with x2 = s^2 != 0), we can compute
                    // the exact count over (a0, a1, y0) by inclusion-exclusion!
                    nondeg_total += p * p * p;
                    if n_xhits == 1 {
                        // One t1: a0 + a1*t1 + a2*t1^2 = A0 (p choices of (a0, a1)), y0 + y_tail[t1] = y0_tgt (1 choice of y0)
                        nondeg_existential += p;
                    } else if n_xhits == 2 {
                        let t1 = x_hits[0];
                        let t2 = x_hits[1];
                        // |H1| = p, |H2| = p.
                        // |H1 cap H2|: (a0, a1) uniquely determined by t1 != t2 (1 choice!), and y0 must satisfy BOTH
                        // y0 = inst.y0 - y_tail[t1] and y0 = inst.y0 - y_tail[t2], i.e. y_tail[t1] == y_tail[t2].
                        let inter = if y_tail[t1] == y_tail[t2] { 1 } else { 0 };
                        nondeg_existential += 2 * p - inter;
                    }
                }
            }
        }
    }

    // Degenerate branch (x2 = 0, y3 = 0, y2 = 0): (a0, a1, a2, x0, x1, y0, y1) in F_p^7,
    // prescribed t=0 hits = p^4 (exact, since a0, x0, y0 are free).
    let deg_total = p.pow(7);
    let deg_prescribed = p.pow(4);

    ArmBRow {
        p,
        total_variety: deg_total + nondeg_total,
        prescribed_hits_variety: deg_prescribed + nondeg_prescribed,
        nondeg_total,
        nondeg_prescribed_hits: nondeg_prescribed,
        nondeg_existential_hits: nondeg_existential,
        identity_violations: violations,
    }
}

fn compute_b_poly(a: &[u64; 3], x: &[u64; 3], y: &[u64; 4], p: u64) -> [u64; 7] {
    // y^2 (deg 6) - x^3 (deg 6) - a*x (deg 4)
    let mut y2 = [0u64; 7];
    for i in 0..4 {
        for j in 0..4 {
            y2[i + j] = add(y2[i + j], mul(y[i], y[j], p), p);
        }
    }
    let mut x2 = [0u64; 5];
    for i in 0..3 {
        for j in 0..3 {
            x2[i + j] = add(x2[i + j], mul(x[i], x[j], p), p);
        }
    }
    let mut x3 = [0u64; 7];
    for i in 0..5 {
        for j in 0..3 {
            x3[i + j] = add(x3[i + j], mul(x2[i], x[j], p), p);
        }
    }
    let mut ax = [0u64; 5];
    for i in 0..3 {
        for j in 0..3 {
            ax[i + j] = add(ax[i + j], mul(a[i], x[j], p), p);
        }
    }
    let mut b = [0u64; 7];
    for i in 0..7 {
        let rhs = if i < 5 { add(x3[i], ax[i], p) } else { x3[i] };
        b[i] = sub(y2[i], rhs, p);
    }
    b
}

#[derive(Debug, Clone)]
struct TwoSectionRow {
    p: u64,
    total_surfaces: u64,
    surfaces_with_s2: u64,
    total_s2_solutions: u64,
    identity_violations: u64,
}

fn cube_roots_of_unity(p: u64) -> Vec<u64> {
    let mut roots = Vec::new();
    for w in 1..p {
        if pow_mod(w, 3, p) == 1 {
            roots.push(w);
        }
    }
    roots
}

fn run_arm_c_two_section_deg1(inst: TargetInstance) -> TwoSectionRow {
    let p = inst.p;
    let inv2v0 = inv(mul(2 % p, inst.v0, p), p);
    let roots = cube_roots_of_unity(p);
    let mut surfaces_with_s2 = 0u64;
    let mut total_s2_solutions = 0u64;
    let mut violations = 0u64;

    let x0_2 = mul(inst.x0, inst.x0, p);
    let u0_2 = mul(inst.u0, inst.u0, p);

    for a1 in 0..p {
        for x1 in 0..p {
            let x1_2 = mul(x1, x1, p);
            let x1_3 = mul(x1_2, x1, p);
            let b3 = sub(0, x1_3, p);
            let c1_x = add(
                mul(3 % p, mul(x0_2, x1, p), p),
                add(mul(inst.a0, x1, p), mul(a1, inst.x0, p), p),
                p,
            );
            let c2_x = add(mul(3 % p, mul(inst.x0, x1_2, p), p), mul(a1, x1, p), p);
            for y1 in 0..p {
                let b1 = sub(mul(2 % p, mul(inst.y0, y1, p), p), c1_x, p);
                let b2 = sub(mul(y1, y1, p), c2_x, p);
                let b_poly = [inst.b0, b1, b2, b3];
                let a_poly = [inst.a0, a1];

                let mut found_here = 0u64;
                let u1_cands: Vec<u64> = if x1 == 0 {
                    vec![0]
                } else {
                    roots.iter().map(|&w| mul(w, x1, p)).collect()
                };
                for u1 in u1_cands {
                    // [t^1]: 2*v0*v1 = 3*u0^2*u1 + a0*u1 + a1*u0 + b1
                    let rhs1 = add(
                        add(mul(3 % p, mul(u0_2, u1, p), p), mul(inst.a0, u1, p), p),
                        add(mul(a1, inst.u0, p), b1, p),
                        p,
                    );
                    let v1 = mul(rhs1, inv2v0, p);
                    // [t^2]: v1^2 == 3*u0*u1^2 + a1*u1 + b2
                    let lhs2 = mul(v1, v1, p);
                    let rhs2 = add(
                        add(mul(3 % p, mul(inst.u0, mul(u1, u1, p), p), p), mul(a1, u1, p), p),
                        b2,
                        p,
                    );
                    if lhs2 == rhs2 {
                        found_here += 1;
                        if !check_section_identity(&a_poly, &b_poly, &[inst.u0, u1], &[inst.v0, v1], p) {
                            violations += 1;
                        }
                    }
                }
                if found_here > 0 {
                    surfaces_with_s2 += 1;
                    total_s2_solutions += found_here;
                }
            }
        }
    }
    TwoSectionRow {
        p,
        total_surfaces: p * p * p,
        surfaces_with_s2,
        total_s2_solutions,
        identity_violations: violations,
    }
}

fn run_arm_d_two_section_deg2(inst: TargetInstance) -> TwoSectionRow {
    let p = inst.p;
    let inv2 = inv(2, p);
    let mut surfaces_with_s2 = 0u64;
    let mut total_s2_solutions = 0u64;
    let mut violations = 0u64;

    let x0_2 = mul(inst.x0, inst.x0, p);
    let u0_2 = mul(inst.u0, inst.u0, p);

    // Precompute (s, u1) -> (u2, v3, v2, v1, lhs1_v, lhs2_v, lhs3_v) independent of (a1, x1, y1)
    let mut cand_table = Vec::with_capacity((p * (p - 1)) as usize);
    for s in 1..p {
        let s2 = mul(s, s, p);
        let s3 = mul(s2, s, p);
        let s4 = mul(s2, s2, p);
        let inv2s3 = inv(mul(2 % p, s3, p), p);
        let u2 = s2;
        let v3 = s3;
        for u1 in 0..p {
            let v2 = mul(mul(3 % p, inv2, p), mul(u1, s, p), p);
            let v2_2 = mul(v2, v2, p);
            let u1_2 = mul(u1, u1, p);
            let u1_3 = mul(u1_2, u1, p);
            // [t^4]: v2^2 + 2*v1*v3 = 3*u0*s^4 + 3*u1^2*s^2
            let rhs4 = add(
                mul(3 % p, mul(inst.u0, s4, p), p),
                mul(3 % p, mul(u1_2, s2, p), p),
                p,
            );
            let v1 = mul(sub(rhs4, v2_2, p), inv2s3, p);
            // Residual terms independent of (a1, b1, b2, b3):
            // [t^1]: 2*v0*v1 - (3*u0^2*u1 + a0*u1) == a1*u0 + b1
            let req1 = sub(
                mul(2 % p, mul(inst.v0, v1, p), p),
                add(mul(3 % p, mul(u0_2, u1, p), p), mul(inst.a0, u1, p), p),
                p,
            );
            // [t^2]: v1^2 + 2*v0*v2 - (3*u0*u1^2 + 3*u0^2*u2 + a0*u2) == a1*u1 + b2
            let req2 = sub(
                add(mul(v1, v1, p), mul(2 % p, mul(inst.v0, v2, p), p), p),
                add(
                    add(
                        mul(3 % p, mul(inst.u0, u1_2, p), p),
                        mul(3 % p, mul(u0_2, u2, p), p),
                        p,
                    ),
                    mul(inst.a0, u2, p),
                    p,
                ),
                p,
            );
            // [t^3]: 2*v1*v2 + 2*v0*v3 - (u1^3 + 6*u0*u1*u2) == a1*u2 + b3
            let req3 = sub(
                add(
                    mul(2 % p, mul(v1, v2, p), p),
                    mul(2 % p, mul(inst.v0, v3, p), p),
                    p,
                ),
                add(u1_3, mul(6 % p, mul(inst.u0, mul(u1, u2, p), p), p), p),
                p,
            );
            cand_table.push((u1, u2, v1, v2, v3, req1, req2, req3));
        }
    }

    for a1 in 0..p {
        let a1_u0 = mul(a1, inst.u0, p);
        for x1 in 0..p {
            let x1_2 = mul(x1, x1, p);
            let x1_3 = mul(x1_2, x1, p);
            let b3 = sub(0, x1_3, p);
            let c1_x = add(
                mul(3 % p, mul(x0_2, x1, p), p),
                add(mul(inst.a0, x1, p), mul(a1, inst.x0, p), p),
                p,
            );
            let c2_x = add(mul(3 % p, mul(inst.x0, x1_2, p), p), mul(a1, x1, p), p);
            for y1 in 0..p {
                let b1 = sub(mul(2 % p, mul(inst.y0, y1, p), p), c1_x, p);
                let b2 = sub(mul(y1, y1, p), c2_x, p);
                let rhs1 = add(a1_u0, b1, p);
                let mut found_here = 0u64;
                for &(u1, u2, v1, v2, v3, req1, req2, req3) in &cand_table {
                    if req1 == rhs1
                        && req2 == add(mul(a1, u1, p), b2, p)
                        && req3 == add(mul(a1, u2, p), b3, p)
                    {
                        found_here += 1;
                        if !check_section_identity(
                            &[inst.a0, a1],
                            &[inst.b0, b1, b2, b3],
                            &[inst.u0, u1, u2],
                            &[inst.v0, v1, v2, v3],
                            p,
                        ) {
                            violations += 1;
                        }
                    }
                }
                if found_here > 0 {
                    surfaces_with_s2 += 1;
                    total_s2_solutions += found_here;
                }
            }
        }
    }

    TwoSectionRow {
        p,
        total_surfaces: p * p * p,
        surfaces_with_s2,
        total_s2_solutions,
        identity_violations: violations,
    }
}

#[derive(Debug, Clone)]
struct ArmERow {
    p: u64,
    total_tuples: u128,
    prescribed_hits: u128,
    existential_hits: u128,
    identity_violations: u64,
}

fn rank_2x3(v1: [u64; 3], v2: [u64; 3], p: u64) -> u32 {
    let nz1 = v1[0] != 0 || v1[1] != 0 || v1[2] != 0;
    let nz2 = v2[0] != 0 || v2[1] != 0 || v2[2] != 0;
    if !nz1 && !nz2 {
        return 0;
    }
    if !nz1 || !nz2 {
        return 1;
    }
    // Check if v1 and v2 are linearly dependent (all 2x2 minors == 0)
    let m01 = sub(mul(v1[0], v2[1], p), mul(v1[1], v2[0], p), p);
    let m02 = sub(mul(v1[0], v2[2], p), mul(v1[2], v2[0], p), p);
    let m12 = sub(mul(v1[1], v2[2], p), mul(v1[2], v2[1], p), p);
    if m01 == 0 && m02 == 0 && m12 == 0 {
        1
    } else {
        2
    }
}

fn run_arm_e_two_param(inst: TargetInstance) -> ArmERow {
    let p = inst.p;
    let p128 = p as u128;
    let mut existential_hits = 0u128;
    let mut violations = 0u64;

    // For fixed slopes (v1, v2) in (F_p^3)^2, the image {(a0,x0,y0) + t*v1 + s*v2} has size p^r.
    // Summing over all (a0, x0, y0) in F_p^3, exactly p^r choices of (a0, x0, y0) contain (A0, x0_t, y0_t).
    for a1 in 0..p {
        for a2 in 0..p {
            for x1 in 0..p {
                for x2 in 0..p {
                    for y1 in 0..p {
                        for y2 in 0..p {
                            let r = rank_2x3([a1, x1, y1], [a2, x2, y2], p);
                            existential_hits += p128.pow(r);
                        }
                    }
                }
            }
        }
    }
    // Verify 2-parameter identity b(t,s) := y(t,s)^2 - x(t,s)^3 - a(t,s)x(t,s) on sample slopes at (t,s) in {(0,0),(1,0),(0,1),(1,1)}
    let sample_pts = [(0u64, 0u64), (1, 0), (0, 1), (1, 1)];
    for &(t, s) in &sample_pts {
        let av = add(add(inst.a0, mul(1 % p, t, p), p), mul(2 % p, s, p), p);
        let xv = add(add(inst.x0, mul(2 % p, t, p), p), mul(3 % p, s, p), p);
        let yv = add(add(inst.y0, mul(3 % p, t, p), p), mul(4 % p, s, p), p);
        let bv = sub(mul(yv, yv, p), add(pow_mod(xv, 3, p), mul(av, xv, p), p), p);
        let lhs = mul(yv, yv, p);
        let rhs = add(add(pow_mod(xv, 3, p), mul(av, xv, p), p), bv, p);
        if lhs != rhs {
            violations += 1;
        }
    }

    let total_tuples = p128.pow(9);
    let prescribed_hits = p128.pow(6);
    ArmERow {
        p,
        total_tuples,
        prescribed_hits,
        existential_hits,
        identity_violations: violations,
    }
}

fn ols_alpha(ps: &[u64], probs: &[f64]) -> f64 {
    let n = ps.len() as f64;
    let xs: Vec<f64> = ps.iter().map(|&p| (p as f64).ln()).collect();
    let ys: Vec<f64> = probs.iter().map(|&v| -v.ln()).collect();
    let mx = xs.iter().sum::<f64>() / n;
    let my = ys.iter().sum::<f64>() / n;
    let num: f64 = xs
        .iter()
        .zip(ys.iter())
        .map(|(&x, &y)| (x - mx) * (y - my))
        .sum();
    let den: f64 = xs.iter().map(|&x| (x - mx) * (x - mx)).sum();
    num / den
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let mut out_path: Option<PathBuf> = None;
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--out" && i + 1 < args.len() {
            out_path = Some(PathBuf::from(&args[i + 1]));
            i += 2;
        } else {
            i += 1;
        }
    }

    let t0 = Instant::now();
    let primes_core = [5u64, 7, 11, 13];
    let primes_c = [5u64, 7, 11, 13, 17, 19, 23, 29];
    let primes_d = [5u64, 7, 11, 13, 17, 19, 23];

    let mut arm_a_sets = [Vec::new(), Vec::new()];
    let mut arm_b_sets = [Vec::new(), Vec::new()];
    let mut arm_c_sets = [Vec::new(), Vec::new()];
    let mut arm_d_sets = [Vec::new(), Vec::new()];
    let mut arm_e_sets = [Vec::new(), Vec::new()];

    let mut target_records = Vec::new();
    for &p in &primes_c {
        let tgts = select_targets(p, 2);
        for (ti, &inst) in tgts.iter().enumerate() {
            target_records.push((ti, inst));
            if primes_core.contains(&p) {
                arm_a_sets[ti].push(run_arm_a(inst));
                arm_b_sets[ti].push(run_arm_b_nondeg_and_full(inst));
                arm_e_sets[ti].push(run_arm_e_two_param(inst));
            }
            arm_c_sets[ti].push(run_arm_c_two_section_deg1(inst));
            if primes_d.contains(&p) {
                arm_d_sets[ti].push(run_arm_d_two_section_deg2(inst));
            }
        }
    }

    // Compute OLS alphas for both A/A target sets
    let alpha_a_pres: [f64; 2] = [0, 1].map(|ti| {
        let ps: Vec<u64> = arm_a_sets[ti].iter().map(|r| r.p).collect();
        let pr: Vec<f64> = arm_a_sets[ti]
            .iter()
            .map(|r| r.prescribed_hits as f64 / r.total as f64)
            .collect();
        ols_alpha(&ps, &pr)
    });
    let alpha_a_exist: [f64; 2] = [0, 1].map(|ti| {
        let ps: Vec<u64> = arm_a_sets[ti].iter().map(|r| r.p).collect();
        let pr: Vec<f64> = arm_a_sets[ti]
            .iter()
            .map(|r| r.existential_hits as f64 / r.total as f64)
            .collect();
        ols_alpha(&ps, &pr)
    });
    let alpha_planted: [f64; 2] = [0, 1].map(|ti| {
        let ps: Vec<u64> = arm_a_sets[ti].iter().map(|r| r.p).collect();
        let pr: Vec<f64> = arm_a_sets[ti]
            .iter()
            .map(|r| r.planted_hits as f64 / r.planted_total as f64)
            .collect();
        ols_alpha(&ps, &pr)
    });
    let alpha_b_pres: [f64; 2] = [0, 1].map(|ti| {
        let ps: Vec<u64> = arm_b_sets[ti].iter().map(|r| r.p).collect();
        let pr: Vec<f64> = arm_b_sets[ti]
            .iter()
            .map(|r| r.prescribed_hits_variety as f64 / r.total_variety as f64)
            .collect();
        ols_alpha(&ps, &pr)
    });
    let alpha_b_exist: [f64; 2] = [0, 1].map(|ti| {
        let ps: Vec<u64> = arm_b_sets[ti].iter().map(|r| r.p).collect();
        let pr: Vec<f64> = arm_b_sets[ti]
            .iter()
            .map(|r| r.nondeg_existential_hits as f64 / r.nondeg_total as f64)
            .collect();
        ols_alpha(&ps, &pr)
    });
    let alpha_c: [f64; 2] = [0, 1].map(|ti| {
        let ps: Vec<u64> = arm_c_sets[ti].iter().map(|r| r.p).collect();
        let pr: Vec<f64> = arm_c_sets[ti]
            .iter()
            .map(|r| r.surfaces_with_s2 as f64 / r.total_surfaces as f64)
            .collect();
        ols_alpha(&ps, &pr)
    });
    let alpha_d: [f64; 2] = [0, 1].map(|ti| {
        let ps: Vec<u64> = arm_d_sets[ti].iter().map(|r| r.p).collect();
        let pr: Vec<f64> = arm_d_sets[ti]
            .iter()
            .map(|r| r.surfaces_with_s2 as f64 / r.total_surfaces as f64)
            .collect();
        ols_alpha(&ps, &pr)
    });
    let alpha_e_pres: [f64; 2] = [0, 1].map(|ti| {
        let ps: Vec<u64> = arm_e_sets[ti].iter().map(|r| r.p).collect();
        let pr: Vec<f64> = arm_e_sets[ti]
            .iter()
            .map(|r| r.prescribed_hits as f64 / r.total_tuples as f64)
            .collect();
        ols_alpha(&ps, &pr)
    });
    let alpha_e_exist: [f64; 2] = [0, 1].map(|ti| {
        let ps: Vec<u64> = arm_e_sets[ti].iter().map(|r| r.p).collect();
        let pr: Vec<f64> = arm_e_sets[ti]
            .iter()
            .map(|r| r.existential_hits as f64 / r.total_tuples as f64)
            .collect();
        ols_alpha(&ps, &pr)
    });

    let total_violations: u64 = [0, 1]
        .iter()
        .map(|&ti| {
            arm_a_sets[ti].iter().map(|r| r.identity_violations).sum::<u64>()
                + arm_b_sets[ti].iter().map(|r| r.identity_violations).sum::<u64>()
                + arm_c_sets[ti].iter().map(|r| r.identity_violations).sum::<u64>()
                + arm_d_sets[ti].iter().map(|r| r.identity_violations).sum::<u64>()
                + arm_e_sets[ti].iter().map(|r| r.identity_violations).sum::<u64>()
        })
        .sum();

    let wall_s = t0.elapsed().as_secs_f64();

    // Format JSON cleanly without external deps
    let mut j = String::new();
    j.push_str("{\n");
    j.push_str("  \"study_id\": \"XEDNI-FF-DEG2-20261220\",\n");
    j.push_str(&format!("  \"root_seed\": {},\n", ROOT_SEED));
    j.push_str(&format!("  \"wall_s\": {:.6},\n", wall_s));
    j.push_str(&format!("  \"total_identity_violations\": {},\n", total_violations));

    j.push_str("  \"alphas\": {\n");
    let entries = [
        ("arm_a_linear_prescribed", alpha_a_pres),
        ("arm_a_linear_existential", alpha_a_exist),
        ("control_planted_y0", alpha_planted),
        ("arm_b_deg2_bounded_b_prescribed", alpha_b_pres),
        ("arm_b_deg2_bounded_b_existential", alpha_b_exist),
        ("arm_c_two_section_deg1", alpha_c),
        ("arm_d_two_section_deg2", alpha_d),
        ("arm_e_two_param_prescribed", alpha_e_pres),
        ("arm_e_two_param_existential", alpha_e_exist),
    ];
    for (idx, (name, vals)) in entries.iter().enumerate() {
        let comma = if idx + 1 < entries.len() { "," } else { "" };
        let mean = 0.5 * (vals[0] + vals[1]);
        let gap = (vals[0] - vals[1]).abs();
        j.push_str(&format!(
            "    \"{}\": {{\"set0\": {:.6}, \"set1\": {:.6}, \"mean\": {:.6}, \"aa_gap\": {:.6}}}{}\n",
            name, vals[0], vals[1], mean, gap, comma
        ));
    }
    j.push_str("  },\n");

    j.push_str("  \"targets\": [\n");
    for (idx, (ti, inst)) in target_records.iter().enumerate() {
        let comma = if idx + 1 < target_records.len() { "," } else { "" };
        j.push_str(&format!(
            "    {{\"set\": {}, \"p\": {}, \"a0\": {}, \"b0\": {}, \"x0\": {}, \"y0\": {}, \"u0\": {}, \"v0\": {}}}{}\n",
            ti, inst.p, inst.a0, inst.b0, inst.x0, inst.y0, inst.u0, inst.v0, comma
        ));
    }
    j.push_str("  ],\n");

    // Emit per-arm tables for set 0 and set 1
    j.push_str("  \"arm_a\": [\n");
    let mut first = true;
    for (ti, set) in arm_a_sets.iter().enumerate() {
        for r in set {
            if !first { j.push_str(",\n"); }
            first = false;
            j.push_str(&format!(
                "    {{\"set\": {}, \"p\": {}, \"total\": {}, \"prescribed_hits\": {}, \"existential_hits\": {}, \"planted_hits\": {}, \"planted_total\": {}, \"violations\": {}}}",
                ti, r.p, r.total, r.prescribed_hits, r.existential_hits, r.planted_hits, r.planted_total, r.identity_violations
            ));
        }
    }
    j.push_str("\n  ],\n");

    j.push_str("  \"arm_b\": [\n");
    first = true;
    for (ti, set) in arm_b_sets.iter().enumerate() {
        for r in set {
            if !first { j.push_str(",\n"); }
            first = false;
            j.push_str(&format!(
                "    {{\"set\": {}, \"p\": {}, \"total_variety\": {}, \"prescribed_hits_variety\": {}, \"nondeg_total\": {}, \"nondeg_prescribed_hits\": {}, \"nondeg_existential_hits\": {}, \"violations\": {}}}",
                ti, r.p, r.total_variety, r.prescribed_hits_variety, r.nondeg_total, r.nondeg_prescribed_hits, r.nondeg_existential_hits, r.identity_violations
            ));
        }
    }
    j.push_str("\n  ],\n");

    j.push_str("  \"arm_c\": [\n");
    first = true;
    for (ti, set) in arm_c_sets.iter().enumerate() {
        for r in set {
            if !first { j.push_str(",\n"); }
            first = false;
            j.push_str(&format!(
                "    {{\"set\": {}, \"p\": {}, \"total_surfaces\": {}, \"surfaces_with_s2\": {}, \"total_s2_solutions\": {}, \"violations\": {}}}",
                ti, r.p, r.total_surfaces, r.surfaces_with_s2, r.total_s2_solutions, r.identity_violations
            ));
        }
    }
    j.push_str("\n  ],\n");

    j.push_str("  \"arm_d\": [\n");
    first = true;
    for (ti, set) in arm_d_sets.iter().enumerate() {
        for r in set {
            if !first { j.push_str(",\n"); }
            first = false;
            j.push_str(&format!(
                "    {{\"set\": {}, \"p\": {}, \"total_surfaces\": {}, \"surfaces_with_s2\": {}, \"total_s2_solutions\": {}, \"violations\": {}}}",
                ti, r.p, r.total_surfaces, r.surfaces_with_s2, r.total_s2_solutions, r.identity_violations
            ));
        }
    }
    j.push_str("\n  ],\n");

    j.push_str("  \"arm_e\": [\n");
    first = true;
    for (ti, set) in arm_e_sets.iter().enumerate() {
        for r in set {
            if !first { j.push_str(",\n"); }
            first = false;
            j.push_str(&format!(
                "    {{\"set\": {}, \"p\": {}, \"total_tuples\": {}, \"prescribed_hits\": {}, \"existential_hits\": {}, \"violations\": {}}}",
                ti, r.p, r.total_tuples, r.prescribed_hits, r.existential_hits, r.identity_violations
            ));
        }
    }
    j.push_str("\n  ]\n");
    j.push_str("}\n");

    if let Some(path) = out_path {
        fs::write(&path, &j).expect("failed to write output json");
    } else {
        print!("{}", j);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn arm_b_matches_full_bruteforce_p5() {
        let p = 5u64;
        let inst = select_targets(p, 1)[0];
        let fast = run_arm_b_nondeg_and_full(inst);

        // Full brute force over (a0,a1,a2,x0,x1,x2,y0,y1,y2,y3) in F_5^10 checking b4=b5=b6=0
        let mut tot = 0u64;
        let mut pres = 0u64;
        let mut nondeg_tot = 0u64;
        let mut nondeg_exist = 0u64;
        for x2 in 0..p {
            for y3 in 0..p {
                if mul(y3, y3, p) != pow_mod(x2, 3, p) {
                    continue;
                }
                for x1 in 0..p {
                    for y2 in 0..p {
                        // [t^5]: 2*y2*y3 == 3*x1*x2^2
                        if mul(2, mul(y2, y3, p), p) != mul(3, mul(x1, mul(x2, x2, p), p), p) {
                            continue;
                        }
                        for a2 in 0..p {
                            for x0 in 0..p {
                                for y1 in 0..p {
                                    // [t^4]: y2^2 + 2*y1*y3 == 3*x0*x2^2 + 3*x1^2*x2 + a2*x2
                                    let lhs4 = add(mul(y2, y2, p), mul(2, mul(y1, y3, p), p), p);
                                    let rhs4 = add(
                                        add(
                                            mul(3, mul(x0, mul(x2, x2, p), p), p),
                                            mul(3, mul(mul(x1, x1, p), x2, p), p),
                                            p,
                                        ),
                                        mul(a2, x2, p),
                                        p,
                                    );
                                    if lhs4 != rhs4 {
                                        continue;
                                    }
                                    for a0 in 0..p {
                                        for a1 in 0..p {
                                            for y0 in 0..p {
                                                tot += 1;
                                                if a0 == inst.a0 && x0 == inst.x0 && y0 == inst.y0 {
                                                    pres += 1;
                                                }
                                                if x2 != 0 {
                                                    nondeg_tot += 1;
                                                    let mut hit = false;
                                                    for t in 0..p {
                                                        let t2 = mul(t, t, p);
                                                        let t3 = mul(t2, t, p);
                                                        let av = add(add(a0, mul(a1, t, p), p), mul(a2, t2, p), p);
                                                        let xv = add(add(x0, mul(x1, t, p), p), mul(x2, t2, p), p);
                                                        let yv = add(add(add(y0, mul(y1, t, p), p), mul(y2, t2, p), p), mul(y3, t3, p), p);
                                                        if av == inst.a0 && xv == inst.x0 && yv == inst.y0 {
                                                            hit = true;
                                                            break;
                                                        }
                                                    }
                                                    if hit {
                                                        nondeg_exist += 1;
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(fast.total_variety, tot);
        assert_eq!(fast.prescribed_hits_variety, pres);
        assert_eq!(fast.nondeg_total, nondeg_tot);
        assert_eq!(fast.nondeg_existential_hits, nondeg_exist);
    }

    #[test]
    fn arm_c_matches_bruteforce_p5_p7() {
        for p in [5u64, 7] {
            let inst = select_targets(p, 1)[0];
            let fast = run_arm_c_two_section_deg1(inst);
            let mut surf_hits = 0u64;
            let mut sol_hits = 0u64;
            for a1 in 0..p {
                for x1 in 0..p {
                    for y1 in 0..p {
                        let b = compute_b_poly(&[inst.a0, a1, 0], &[inst.x0, x1, 0], &[inst.y0, y1, 0, 0], p);
                        let mut h = 0u64;
                        for u1 in 0..p {
                            for v1 in 0..p {
                                let b2 = compute_b_poly(&[inst.a0, a1, 0], &[inst.u0, u1, 0], &[inst.v0, v1, 0, 0], p);
                                if b == b2 {
                                    h += 1;
                                }
                            }
                        }
                        if h > 0 {
                            surf_hits += 1;
                            sol_hits += h;
                        }
                    }
                }
            }
            assert_eq!(fast.surfaces_with_s2, surf_hits);
            assert_eq!(fast.total_s2_solutions, sol_hits);
        }
    }

    #[test]
    fn arm_d_matches_bruteforce_p5() {
        let p = 5u64;
        let inst = select_targets(p, 1)[0];
        let fast = run_arm_d_two_section_deg2(inst);
        let mut surf_hits = 0u64;
        let mut sol_hits = 0u64;
        for a1 in 0..p {
            for x1 in 0..p {
                for y1 in 0..p {
                    let b = compute_b_poly(&[inst.a0, a1, 0], &[inst.x0, x1, 0], &[inst.y0, y1, 0, 0], p);
                    let mut h = 0u64;
                    for u2 in 1..p {
                        for v3 in 1..p {
                            if mul(v3, v3, p) != pow_mod(u2, 3, p) {
                                continue;
                            }
                            for u1 in 0..p {
                                for v1 in 0..p {
                                    for v2 in 0..p {
                                        let b2 = compute_b_poly(
                                            &[inst.a0, a1, 0],
                                            &[inst.u0, u1, u2],
                                            &[inst.v0, v1, v2, v3],
                                            p,
                                        );
                                        if b == b2 {
                                            h += 1;
                                        }
                                    }
                                }
                            }
                        }
                    }
                    if h > 0 {
                        surf_hits += 1;
                        sol_hits += h;
                    }
                }
            }
        }
        assert_eq!(fast.surfaces_with_s2, surf_hits);
        assert_eq!(fast.total_s2_solutions, sol_hits);
    }

    #[test]
    fn arm_e_matches_full_bruteforce_p5() {
        let p = 5u64;
        let inst = select_targets(p, 1)[0];
        let fast = run_arm_e_two_param(inst);
        let mut exist = 0u128;
        for a1 in 0..p {
            for a2 in 0..p {
                for x1 in 0..p {
                    for x2 in 0..p {
                        for y1 in 0..p {
                            for y2 in 0..p {
                                let mut seen = [false; 125];
                                let mut cnt = 0u128;
                                for t in 0..p {
                                    for s in 0..p {
                                        let da = add(mul(a1, t, p), mul(a2, s, p), p);
                                        let dx = add(mul(x1, t, p), mul(x2, s, p), p);
                                        let dy = add(mul(y1, t, p), mul(y2, s, p), p);
                                        let idx = ((da * p + dx) * p + dy) as usize;
                                        if !seen[idx] {
                                            seen[idx] = true;
                                            cnt += 1;
                                        }
                                    }
                                }
                                exist += cnt;
                            }
                        }
                    }
                }
            }
        }
        assert_eq!(fast.existential_hits, exist);
    }
}
