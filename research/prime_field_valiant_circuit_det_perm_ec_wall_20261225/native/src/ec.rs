//! Prime-field short Weierstrass elliptic curves E(F_p): y^2 = x^3 + a*x + b,
//! exact forward double-and-add & Brier-Joye x-only Montgomery-ladder SLPs,
//! prime-order curve generation, and O(1)-memory W=16 negation Pollard rho.

use std::collections::HashMap;

use crate::fp::{
    add_mod, c_add, c_inv, c_mul, c_sub, inv_mod, is_prime_u64, legendre_symbol, mul_mod,
    sqrt_mod, sub_mod, OpsCounter, SplitMix64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub gen: Point,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine { x, y } => {
                let lhs = mul_mod(y, y, self.p);
                let x2 = mul_mod(x, x, self.p);
                let x3 = mul_mod(x2, x, self.p);
                let ax = mul_mod(self.a, x, self.p);
                let rhs = add_mod(add_mod(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine { x, y } => {
                if y == 0 {
                    Point::Affine { x, y: 0 }
                } else {
                    Point::Affine { x, y: self.p - y }
                }
            }
        }
    }

    pub fn add_counted(&self, p1: Point, p2: Point, ops: &mut OpsCounter) -> Point {
        let p = self.p;
        match (p1, p2) {
            (Point::Inf, q) => q,
            (q, Point::Inf) => q,
            (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) => {
                if x1 == x2 {
                    if add_mod(y1, y2, p) == 0 {
                        return Point::Inf;
                    }
                    // Point doubling
                    let x1_sq = c_mul(x1, x1, p, ops);
                    let three_x1_sq = c_add(c_add(x1_sq, x1_sq, p, ops), x1_sq, p, ops);
                    let num = c_add(three_x1_sq, self.a, p, ops);
                    let den = c_add(y1, y1, p, ops);
                    let inv_den = c_inv(den, p, ops).expect("2*y1 != 0");
                    let lam = c_mul(num, inv_den, p, ops);
                    let lam2 = c_mul(lam, lam, p, ops);
                    let two_x1 = c_add(x1, x1, p, ops);
                    let x3 = c_sub(lam2, two_x1, p, ops);
                    let dx = c_sub(x1, x3, p, ops);
                    let y3 = c_sub(c_mul(lam, dx, p, ops), y1, p, ops);
                    Point::Affine { x: x3, y: y3 }
                } else {
                    let num = c_sub(y2, y1, p, ops);
                    let den = c_sub(x2, x1, p, ops);
                    let inv_den = c_inv(den, p, ops).expect("x2 != x1");
                    let lam = c_mul(num, inv_den, p, ops);
                    let lam2 = c_mul(lam, lam, p, ops);
                    let x3 = c_sub(c_sub(lam2, x1, p, ops), x2, p, ops);
                    let dx = c_sub(x1, x3, p, ops);
                    let y3 = c_sub(c_mul(lam, dx, p, ops), y1, p, ops);
                    Point::Affine { x: x3, y: y3 }
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        let mut ops = OpsCounter::default();
        self.add_counted(p1, p2, &mut ops)
    }

    /// Forward double-and-add SLP: returns (point, ops, doubles, adds, depth).
    pub fn scalar_mul_daa(&self, mut k: u64, base: Point) -> (Point, OpsCounter, u32, u32, u32) {
        let mut ops = OpsCounter::default();
        if k == 0 || matches!(base, Point::Inf) {
            return (Point::Inf, ops, 0, 0, 0);
        }
        let mut acc = Point::Inf;
        let mut cur = base;
        let mut doubles = 0u32;
        let mut adds = 0u32;
        let bits = 64 - k.leading_zeros();
        while k > 0 {
            if (k & 1) == 1 {
                if !matches!(acc, Point::Inf) {
                    adds += 1;
                }
                acc = self.add_counted(acc, cur, &mut ops);
            }
            k >>= 1;
            if k > 0 {
                cur = self.add_counted(cur, cur, &mut ops);
                doubles += 1;
            }
        }
        (acc, ops, doubles, adds, bits)
    }

    pub fn scalar_mul(&self, k: u64, base: Point) -> Point {
        self.scalar_mul_daa(k, base).0
    }

    /// Brier-Joye (2002) x-only projective Montgomery-ladder SLP on short Weierstrass
    /// y^2 = x^3 + a*x + b. Returns (x([k]G), ops, ladder_steps, depth).
    /// Requires 1 <= k < order and base = Affine { x: x_g, .. }.
    pub fn scalar_mul_montgomery_xonly(&self, k: u64, base: Point) -> (u64, OpsCounter, u32, u32) {
        let mut ops = OpsCounter::default();
        let Point::Affine { x: x_g, .. } = base else {
            panic!("montgomery ladder requires affine base");
        };
        assert!(k >= 1);
        if k == 1 {
            return (x_g, ops, 0, 1);
        }
        let p = self.p;
        let a = self.a;
        let b = self.b;

        let x_dbl = |x1: u64, z1: u64, ops: &mut OpsCounter| -> (u64, u64) {
            let x1_2 = c_mul(x1, x1, p, ops);
            let z1_2 = c_mul(z1, z1, p, ops);
            let az2 = c_mul(a, z1_2, p, ops);
            let t1 = c_sub(x1_2, az2, p, ops);
            let t1_2 = c_mul(t1, t1, p, ops);
            let z1_3 = c_mul(z1_2, z1, p, ops);
            let bz3 = c_mul(b, z1_3, p, ops);
            let bxz3 = c_mul(x1, bz3, p, ops);
            let two_bxz3 = c_add(bxz3, bxz3, p, ops);
            let four_bxz3 = c_add(two_bxz3, two_bxz3, p, ops);
            let eight_bxz3 = c_add(four_bxz3, four_bxz3, p, ops);
            let x2 = c_sub(t1_2, eight_bxz3, p, ops);

            let x1_3 = c_mul(x1_2, x1, p, ops);
            let axz2 = c_mul(x1, az2, p, ops);
            let inner = c_add(c_add(x1_3, axz2, p, ops), bz3, p, ops);
            let z_inner = c_mul(z1, inner, p, ops);
            let two_z = c_add(z_inner, z_inner, p, ops);
            let z2 = c_add(two_z, two_z, p, ops);
            (x2, z2)
        };

        let x_dadd = |x1: u64, z1: u64, x2: u64, z2: u64, xd: u64, ops: &mut OpsCounter| -> (u64, u64) {
            let x1z2 = c_mul(x1, z2, p, ops);
            let x2z1 = c_mul(x2, z1, p, ops);
            let sum_xz = c_add(x1z2, x2z1, p, ops);
            let diff_xz = c_sub(x1z2, x2z1, p, ops);
            let z_out = c_mul(diff_xz, diff_xz, p, ops);

            let x1x2 = c_mul(x1, x2, p, ops);
            let z1z2 = c_mul(z1, z2, p, ops);
            let az1z2 = c_mul(a, z1z2, p, ops);
            let term1 = c_mul(sum_xz, c_add(x1x2, az1z2, p, ops), p, ops);
            let z1z2_2 = c_mul(z1z2, z1z2, p, ops);
            let bz2 = c_mul(b, z1z2_2, p, ops);
            let two_bz2 = c_add(bz2, bz2, p, ops);
            let num_half = c_add(term1, two_bz2, p, ops);
            let num_full = c_add(num_half, num_half, p, ops);
            let xd_z = c_mul(xd, z_out, p, ops);
            let x_out = c_sub(num_full, xd_z, p, ops);
            (x_out, z_out)
        };

        let (mut r0x, mut r0z) = (x_g, 1u64);
        let (mut r1x, mut r1z) = x_dbl(x_g, 1, &mut ops);
        let bit_len = 64 - k.leading_zeros();
        let mut steps = 1u32;

        for bit_idx in (0..(bit_len - 1)).rev() {
            let bit = (k >> bit_idx) & 1;
            if bit == 0 {
                let (nx1, nz1) = x_dadd(r0x, r0z, r1x, r1z, x_g, &mut ops);
                let (nx0, nz0) = x_dbl(r0x, r0z, &mut ops);
                r0x = nx0;
                r0z = nz0;
                r1x = nx1;
                r1z = nz1;
            } else {
                let (nx0, nz0) = x_dadd(r0x, r0z, r1x, r1z, x_g, &mut ops);
                let (nx1, nz1) = x_dbl(r1x, r1z, &mut ops);
                r0x = nx0;
                r0z = nz0;
                r1x = nx1;
                r1z = nz1;
            }
            steps += 1;
        }
        let inv_z = c_inv(r0z, p, &mut ops).expect("r0z != 0 for 1 <= k < N");
        let x_out = c_mul(r0x, inv_z, p, &mut ops);
        (x_out, ops, steps, bit_len)
    }
}

/// Exact group order #E(F_p) by Legendre sum (fast for p <= 8192).
pub fn count_points_exact_small(p: u64, a: u64, b: u64) -> u64 {
    let mut total: i64 = (p as i64) + 1;
    for x in 0..p {
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
        total += legendre_symbol(rhs, p) as i64;
    }
    total as u64
}

/// Fast exact order of a point P in the Hasse interval [p+1-2*sqrt(p), p+1+2*sqrt(p)]
/// using BSGS. Returns the unique candidate N in the Hasse interval such that [N]P == Inf,
/// if it is unique (always true when N is prime and p > 37).
fn hasse_prime_order_bsgs(p: u64, a: u64, b: u64, pt: Point) -> Option<u64> {
    let dummy = Curve {
        p,
        a,
        b,
        order: 0,
        gen: pt,
    };
    let two_sqrt = ((2.0 * (p as f64).sqrt()).ceil() as u64) + 2;
    let lo = (p + 1).saturating_sub(two_sqrt);
    let hi = p + 1 + two_sqrt;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(1);

    // Baby steps: j*pt for j = 0..m
    let mut baby: HashMap<u64, Vec<(u64, u64)>> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..=m {
        match cur {
            Point::Inf => baby.entry(u64::MAX).or_default().push((0, j)),
            Point::Affine { x, y } => baby.entry(x).or_default().push((y, j)),
        }
        cur = dummy.add(cur, pt);
    }

    // Giant steps: start at Q = [lo]pt, step by [m]pt, look for Q + i*m*pt == -j*pt (Wait: Q + i*m*pt + j*pt == O => [lo + i*m + j]pt == O)
    let step_pt = dummy.scalar_mul(m, pt);
    let mut giant = dummy.scalar_mul(lo, pt);
    let mut candidates = Vec::new();
    let max_i = (width / m) + 2;
    for i in 0..=max_i {
        let base_ord = lo + i * m;
        match giant {
            Point::Inf => {
                if base_ord >= lo && base_ord <= hi {
                    candidates.push(base_ord);
                }
            }
            Point::Affine { x, y } => {
                if let Some(list) = baby.get(&x) {
                    let neg_y = if y == 0 { 0 } else { p - y };
                    for &(by, j) in list {
                        if by == neg_y {
                            let cand = base_ord + j;
                            if cand >= lo && cand <= hi {
                                candidates.push(cand);
                            }
                        }
                    }
                }
            }
        }
        giant = dummy.add(giant, step_pt);
    }
    candidates.sort_unstable();
    candidates.dedup();
    // For prime order > 2*sqrt(p), there is a unique prime in candidates!
    let mut prime_cands: Vec<u64> = candidates.into_iter().filter(|&n| is_prime_u64(n)).collect();
    if prime_cands.len() != 1 {
        return None;
    }
    let n = prime_cands.pop().unwrap();
    if n == p {
        return None; // Exclude anomalous curves
    }
    // Verify [n]pt == Inf and pt != Inf
    if matches!(dummy.scalar_mul(n, pt), Point::Inf) {
        Some(n)
    } else {
        None
    }
}

fn find_random_point(p: u64, a: u64, b: u64, rng: &mut SplitMix64) -> Option<Point> {
    for _ in 0..64 {
        let x = rng.gen_range(p);
        let x2 = mul_mod(x, x, p);
        let rhs = add_mod(add_mod(mul_mod(x2, x, p), mul_mod(a, x, p), p), b, p);
        if let Some(y) = sqrt_mod(rhs, p) {
            if y != 0 {
                return Some(Point::Affine { x, y });
            }
        }
    }
    None
}

/// Generate a cold prime-order non-anomalous short Weierstrass curve E(F_p) with p of `bits` bits.
pub fn generate_prime_order_curve(bits: u32, rng: &mut SplitMix64) -> Curve {
    assert!((7..=30).contains(&bits));
    let lo_p = (1u64 << (bits - 1)) | 1;
    let span = 1u64 << (bits - 1);

    loop {
        let mut p = lo_p + (rng.gen_range(span / 2) * 2);
        while !is_prime_u64(p) || p <= 37 {
            p += 2;
            if p >= (1u64 << bits) {
                p = lo_p;
            }
        }
        for _ in 0..48 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            // Discriminant 4a^3 + 27b^2 != 0 mod p
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            let disc = add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p);
            if disc == 0 {
                continue;
            }
            let Some(pt) = find_random_point(p, a, b, rng) else {
                continue;
            };
            let order_opt = if p <= 1024 {
                let ord = count_points_exact_small(p, a, b);
                if ord != p && is_prime_u64(ord) {
                    Some(ord)
                } else {
                    None
                }
            } else {
                hasse_prime_order_bsgs(p, a, b, pt)
            };
            if let Some(order) = order_opt {
                let curve = Curve {
                    p,
                    a,
                    b,
                    order,
                    gen: pt,
                };
                // Extra sanity: confirm a second independent point also has [order]Q == Inf
                if let Some(pt2) = find_random_point(p, a, b, rng) {
                    if matches!(curve.scalar_mul(order, pt2), Point::Inf) {
                        return curve;
                    }
                }
            }
        }
    }
}

/// Generate `count` distinct small prime-order non-anomalous curves with p in [p_min, p_max].
pub fn generate_small_prime_order_curves(
    p_min: u64,
    p_max: u64,
    count: usize,
    rng: &mut SplitMix64,
) -> Vec<Curve> {
    let primes: Vec<u64> = (p_min..=p_max).filter(|&x| is_prime_u64(x)).collect();
    let mut curves = Vec::with_capacity(count);
    let step = (primes.len() / count).max(1);
    let mut idx = 0usize;
    while curves.len() < count {
        let p = primes[idx % primes.len()];
        idx += step;
        let mut found = None;
        for _ in 0..200 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            let a3 = mul_mod(mul_mod(a, a, p), a, p);
            let b2 = mul_mod(b, b, p);
            if add_mod(mul_mod(4, a3, p), mul_mod(27, b2, p), p) == 0 {
                continue;
            }
            let ord = count_points_exact_small(p, a, b);
            if ord != p && is_prime_u64(ord) && ord >= 83 {
                if let Some(pt) = find_random_point(p, a, b, rng) {
                    let curve = Curve {
                        p,
                        a,
                        b,
                        order: ord,
                        gen: pt,
                    };
                    if matches!(curve.scalar_mul(ord, pt), Point::Inf) {
                        found = Some(curve);
                        break;
                    }
                }
            }
        }
        if let Some(c) = found {
            if !curves.iter().any(|old: &Curve| old.p == c.p && old.a == c.a && old.b == c.b) {
                curves.push(c);
            }
        }
    }
    curves.sort_by_key(|c| c.p);
    curves
}

#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub steps: u64,
    pub ops: OpsCounter,
    pub restarts: u32,
    pub peak_ram_bytes: usize,
}

/// W=16 negation-canonical Pollard rho with Brent cycle detection in O(1) RAM.
pub fn pollard_rho_w16(curve: &Curve, target_q: Point, rng: &mut SplitMix64) -> RhoResult {
    const W: usize = 16;
    let n = curve.order;
    let p = curve.p;
    let mut total_steps = 0u64;
    let mut ops = OpsCounter::default();
    let mut restarts = 0u32;

    // 16 step points + scalars (16 * 32 = 512 B) + 2 walker states (~96 B) = 608 B
    let peak_ram_bytes = W * (std::mem::size_of::<Point>() + 16) + 2 * (std::mem::size_of::<Point>() + 16);

    loop {
        let mut step_pts = [Point::Inf; W];
        let mut step_u = [0u64; W];
        let mut step_v = [0u64; W];
        for j in 0..W {
            let u = 1 + rng.gen_range(n - 1);
            let v = 1 + rng.gen_range(n - 1);
            let pt = curve.add(curve.scalar_mul(u, curve.gen), curve.scalar_mul(v, target_q));
            step_pts[j] = pt;
            step_u[j] = u;
            step_v[j] = v;
        }

        let canonicalize = |pt: Point, a: u64, b: u64| -> (Point, u64, u64, bool) {
            match pt {
                Point::Inf => (Point::Inf, a, b, false),
                Point::Affine { x, y } => {
                    if y > p - y {
                        (
                            Point::Affine { x, y: p - y },
                            if a == 0 { 0 } else { n - a },
                            if b == 0 { 0 } else { n - b },
                            true,
                        )
                    } else {
                        (pt, a, b, false)
                    }
                }
            }
        };

        let hash_idx = |pt: Point| -> usize {
            match pt {
                Point::Inf => 0usize,
                Point::Affine { x, .. } => {
                    ((x.wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) as usize) & (W - 1)
                }
            }
        };

        // Memoryless cycle-free negation step (W=16: 12 adding + 4 doubling branches, plus
        // Wiener-Zuccherato 2-cycle escape via [2]P): eliminates fruitless negation cycles
        // while keeping O(1) RAM and exact sqrt(pi*N/4) negation scaling.
        let next_state = |pt: Point, a: u64, b: u64, ops: &mut OpsCounter| -> (Point, u64, u64) {
            let idx = hash_idx(pt);
            if idx >= 12 {
                let dpt = curve.add_counted(pt, pt, ops);
                let da = add_mod(a, a, n);
                let db = add_mod(b, b, n);
                let (cdpt, cda, cdb, _) = canonicalize(dpt, da, db);
                return (cdpt, cda, cdb);
            }
            let npt = curve.add_counted(pt, step_pts[idx], ops);
            let na = add_mod(a, step_u[idx], n);
            let nb = add_mod(b, step_v[idx], n);
            let (cpt, ca, cb, flipped) = canonicalize(npt, na, nb);
            if flipped && hash_idx(cpt) == idx {
                let dpt = curve.add_counted(pt, pt, ops);
                let da = add_mod(a, a, n);
                let db = add_mod(b, b, n);
                let (cdpt, cda, cdb, _) = canonicalize(dpt, da, db);
                (cdpt, cda, cdb)
            } else {
                (cpt, ca, cb)
            }
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.scalar_mul(a0, curve.gen), curve.scalar_mul(b0, target_q));
        let (mut tort_p, mut tort_a, mut tort_b, _) = canonicalize(p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = next_state(tort_p, tort_a, tort_b, &mut ops);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let max_walk = (20.0 * (n as f64).sqrt()).ceil() as u64 + 256;
        let mut found_collision = false;

        for _ in 0..max_walk {
            if tort_p == hare_p {
                found_collision = true;
                break;
            }
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (np, na, nb) = next_state(hare_p, hare_a, hare_b, &mut ops);
            hare_p = np;
            hare_a = na;
            hare_b = nb;
            lam += 1;
            total_steps += 1;
        }

        if found_collision {
            // Try both tort = hare and tort = -hare
            let db_same = sub_mod(hare_b, tort_b, n);
            if db_same != 0 {
                let da_same = sub_mod(tort_a, hare_a, n);
                let cand = mul_mod(da_same, inv_mod(db_same, n).unwrap(), n);
                if curve.scalar_mul(cand, curve.gen) == target_q {
                    return RhoResult {
                        recovered_k: cand,
                        verified: true,
                        steps: total_steps,
                        ops,
                        restarts,
                        peak_ram_bytes,
                    };
                }
            }
            let db_neg = add_mod(hare_b, tort_b, n);
            if db_neg != 0 {
                let da_neg = sub_mod(0, add_mod(tort_a, hare_a, n), n);
                let cand = mul_mod(da_neg, inv_mod(db_neg, n).unwrap(), n);
                if curve.scalar_mul(cand, curve.gen) == target_q {
                    return RhoResult {
                        recovered_k: cand,
                        verified: true,
                        steps: total_steps,
                        ops,
                        restarts,
                        peak_ram_bytes,
                    };
                }
            }
        }
        restarts += 1;
        assert!(restarts < 32, "Pollard rho exceeded restart cap");
    }
}
