#![forbid(unsafe_code)]

use std::collections::HashMap;

use crate::prng::{is_prime_u64, mod_add, mod_inv, mod_mul, mod_pow, mod_sub, sample_prime_bits, SplitMix64};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Affine(u64, u64),
}

#[derive(Clone, Debug)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    #[cfg_attr(not(test), allow(dead_code))]
    pub full_order: u64,
    pub order: u64,
    #[allow(dead_code)]
    pub cofactor: u64,
    pub g: Point,
    pub bits: u32,
    pub family: &'static str,
}

impl Curve {
    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Affine(x, y) => {
                let lhs = mod_mul(y, y, self.p);
                let x2 = mod_mul(x, x, self.p);
                let x3 = mod_mul(x2, x, self.p);
                let ax = mod_mul(self.a, x, self.p);
                let rhs = mod_add(mod_add(x3, ax, self.p), self.b, self.p);
                lhs == rhs
            }
        }
    }

    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Affine(x, y) => {
                if y == 0 {
                    Point::Affine(x, 0)
                } else {
                    Point::Affine(x, self.p - y)
                }
            }
        }
    }

    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) => q,
            (p, Point::Inf) => p,
            (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
                if x1 == x2 {
                    if mod_add(y1, y2, self.p) == 0 {
                        return Point::Inf;
                    }
                    let num = mod_add(mod_mul(3, mod_mul(x1, x1, self.p), self.p), self.a, self.p);
                    let den = mod_mul(2, y1, self.p);
                    let inv = match mod_inv(den, self.p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_mul(lam, lam, self.p), mod_mul(2, x1, self.p), self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                } else {
                    let num = mod_sub(y2, y1, self.p);
                    let den = mod_sub(x2, x1, self.p);
                    let inv = match mod_inv(den, self.p) {
                        Some(v) => v,
                        None => return Point::Inf,
                    };
                    let lam = mod_mul(num, inv, self.p);
                    let x3 = mod_sub(mod_sub(mod_mul(lam, lam, self.p), x1, self.p), x2, self.p);
                    let y3 = mod_sub(mod_mul(lam, mod_sub(x1, x3, self.p), self.p), y1, self.p);
                    Point::Affine(x3, y3)
                }
            }
        }
    }

    pub fn scalar_mul(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            base = self.add(base, base);
            k >>= 1;
        }
        acc
    }

    /// Count exact group operations (additions + doublings) during double-and-add scalar_mul.
    pub fn scalar_mul_counted(&self, mut k: u64, mut base: Point) -> (Point, u64) {
        let mut acc = Point::Inf;
        let mut ops = 0u64;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
                ops += 1;
            }
            base = self.add(base, base);
            ops += 1;
            k >>= 1;
        }
        (acc, ops)
    }

    pub fn x_coord(pt: Point) -> u64 {
        match pt {
            Point::Inf => 0,
            Point::Affine(x, _) => x,
        }
    }
}

/// Tonelli-Shanks modular square root mod odd prime p.
pub fn sqrt_mod_prime(n: u64, p: u64) -> Option<u64> {
    let n = n % p;
    if n == 0 {
        return Some(0);
    }
    if mod_pow(n, (p - 1) / 2, p) != 1 {
        return None;
    }
    if p % 4 == 3 {
        return Some(mod_pow(n, (p + 1) / 4, p));
    }
    let mut q = p - 1;
    let mut s = 0u32;
    while (q & 1) == 0 {
        q >>= 1;
        s += 1;
    }
    let mut z = 2u64;
    while mod_pow(z, (p - 1) / 2, p) != p - 1 {
        z += 1;
    }
    let mut m = s;
    let mut c = mod_pow(z, q, p);
    let mut t = mod_pow(n, q, p);
    let mut r = mod_pow(n, q.div_ceil(2), p);
    while t != 1 {
        let mut i = 1u32;
        let mut tt = mod_mul(t, t, p);
        while tt != 1 {
            tt = mod_mul(tt, tt, p);
            i += 1;
        }
        let b = mod_pow(c, 1u64 << (m - i - 1), p);
        m = i;
        c = mod_mul(b, b, p);
        t = mod_mul(t, c, p);
        r = mod_mul(r, b, p);
    }
    Some(r)
}

/// Sample a non-infinity point on y^2 = x^3 + a x + b mod p.
fn sample_point(rng: &mut SplitMix64, p: u64, a: u64, b: u64) -> Point {
    loop {
        let x = rng.next_range(p);
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
        if let Some(y) = sqrt_mod_prime(rhs, p) {
            if y != 0 {
                return Point::Affine(x, y);
            }
        }
    }
}

/// Fast O(p^{1/4}) BSGS search for a multiple of `ord(pt)` inside the Hasse interval
/// [p + 1 - 2*sqrt(p), p + 1 + 2*sqrt(p)]. Returns Some(m) if [m]pt == Inf.
fn bsgs_hasse_order(curve: &Curve, pt: Point) -> Option<u64> {
    let p = curve.p;
    let two_sqrt = ((p as f64).sqrt().ceil() as u64) * 2 + 2;
    let center = p + 1;
    let lo = center.saturating_sub(two_sqrt);
    let hi = center + two_sqrt;
    let width = hi - lo + 1;
    let m = ((width as f64).sqrt().ceil() as u64).max(2);

    // Baby steps: j * pt for j in 0..m
    let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
    let mut cur = Point::Inf;
    for j in 0..m {
        table.entry(cur).or_insert(j);
        cur = curve.add(cur, pt);
    }

    // Giant steps: start at [lo]pt, step by [m]pt
    let giant = cur; // [m]pt
    let neg_giant = curve.neg(giant);
    // Look for [lo + i*m]pt == -[j]pt  <=> [lo + i*m + j]pt == Inf
    // Equivalently, step [lo]pt + i * [m]pt and look up neg(gamma) in baby table!
    let mut gamma = curve.scalar_mul(lo, pt);
    let steps = (width / m) + 2;
    for i in 0..=steps {
        let target = curve.neg(gamma);
        if let Some(&j) = table.get(&target) {
            let cand = lo + i * m + j;
            if cand >= lo && cand <= hi && curve.scalar_mul(cand, pt) == Point::Inf {
                return Some(cand);
            }
        }
        gamma = curve.add(gamma, giant);
    }
    let _ = neg_giant;
    None
}

/// Exact Legendre-symbol point count (used in unit tests to cross-check BSGS Hasse order).
#[cfg(test)]
pub fn exact_curve_order_legendre(p: u64, a: u64, b: u64) -> u64 {
    let mut count = 1u64; // point at infinity
    let half = (p - 1) / 2;
    for x in 0..p {
        let x2 = mod_mul(x, x, p);
        let rhs = mod_add(mod_add(mod_mul(x2, x, p), mod_mul(a, x, p), p), b, p);
        if rhs == 0 {
            count += 1;
        } else if mod_pow(rhs, half, p) == 1 {
            count += 2;
        }
    }
    count
}

/// Check non-singularity: 4 a^3 + 27 b^2 != 0 mod p.
fn is_nonsingular(p: u64, a: u64, b: u64) -> bool {
    let a3 = mod_mul(mod_mul(a, a, p), a, p);
    let b2 = mod_mul(b, b, p);
    let disc = mod_add(mod_mul(4, a3, p), mod_mul(27, b2, p), p);
    disc != 0
}

/// Generate a prime-order short-Weierstrass curve of family:
/// - "generic": a != 0, b != 0, prime full_order = N, cofactor = 1, N != p
/// - "j0": a = 0, b != 0, prime full_order = N, cofactor = 1, N != p
/// - "j1728": a != 0, b = 0, cofactor-2 full_order = 2*N with prime N, generator G of exact order N
pub fn generate_curve(rng: &mut SplitMix64, bits: u32, family: &'static str) -> Curve {
    loop {
        let p = sample_prime_bits(rng, bits);
        if p <= 17 {
            continue;
        }
        let (a, b) = match family {
            "j0" => (0u64, rng.next_inclusive(1, p - 1)),
            "j1728" => (rng.next_inclusive(1, p - 1), 0u64),
            _ => (rng.next_inclusive(1, p - 1), rng.next_inclusive(1, p - 1)),
        };
        if !is_nonsingular(p, a, b) {
            continue;
        }
        let tmp = Curve {
            p,
            a,
            b,
            full_order: 0,
            order: 0,
            cofactor: 1,
            g: Point::Inf,
            bits,
            family,
        };
        let pt = sample_point(rng, p, a, b);
        let Some(cand) = bsgs_hasse_order(&tmp, pt) else {
            continue;
        };
        if family == "j1728" {
            // Require full_order = 2 * N with N prime and N != p.
            // Because 2*N > 4*sqrt(p) for p >= 64, cand = 2*N is unique in Hasse interval.
            if cand.is_multiple_of(2) {
                let n = cand / 2;
                if n != p && n > 4 * ((p as f64).sqrt() as u64) && is_prime_u64(n) {
                    let g = tmp.add(pt, pt);
                    if g != Point::Inf && tmp.scalar_mul(n, g) == Point::Inf {
                        // Also verify there is a 2-torsion point (0, 0) so cofactor is genuinely 2.
                        if tmp.is_on_curve(Point::Affine(0, 0)) {
                            return Curve {
                                p,
                                a,
                                b,
                                full_order: cand,
                                order: n,
                                cofactor: 2,
                                g,
                                bits,
                                family,
                            };
                        }
                    }
                }
            }
        } else {
            // Prime order N = #E(F_p), non-anomalous (N != p).
            // Since N > 4*sqrt(p) for all bits >= 10, a prime cand in the Hasse interval
            // is strictly the exact group order #E(F_p).
            if cand != p && cand > 4 * ((p as f64).sqrt() as u64) && is_prime_u64(cand) {
                return Curve {
                    p,
                    a,
                    b,
                    full_order: cand,
                    order: cand,
                    cofactor: 1,
                    g: pt,
                    bits,
                    family,
                };
            }
        }
    }
}

/// Genuine ECDSA signature (r, s) on message hash `h` with nonce `k`.
#[derive(Clone, Copy, Debug)]
pub struct EcdsaSig {
    pub h: u64,
    pub r: u64,
    pub s: u64,
    pub k: u64,
}

/// Sign message hash `h` with secret key `d` and nonce `k`. Returns None if r == 0 or s == 0.
pub fn ecdsa_sign(curve: &Curve, d: u64, h: u64, k: u64) -> Option<EcdsaSig> {
    let n = curve.order;
    if k == 0 || k >= n {
        return None;
    }
    let big_r = curve.scalar_mul(k, curve.g);
    let r = Curve::x_coord(big_r) % n;
    if r == 0 {
        return None;
    }
    let k_inv = mod_inv(k, n)?;
    let s = mod_mul(k_inv, mod_add(h % n, mod_mul(r, d % n, n), n), n);
    if s == 0 {
        return None;
    }
    Some(EcdsaSig { h: h % n, r, s, k })
}

/// Verify ECDSA signature `(r, s)` on `h` against public key `Q = [d]G`.
pub fn ecdsa_verify(curve: &Curve, q_pt: Point, sig: &EcdsaSig) -> bool {
    let n = curve.order;
    if sig.r == 0 || sig.r >= n || sig.s == 0 || sig.s >= n {
        return false;
    }
    let Some(w) = mod_inv(sig.s, n) else {
        return false;
    };
    let u1 = mod_mul(sig.h, w, n);
    let u2 = mod_mul(sig.r, w, n);
    let p1 = curve.scalar_mul(u1, curve.g);
    let p2 = curve.scalar_mul(u2, q_pt);
    let pt = curve.add(p1, p2);
    match pt {
        Point::Inf => false,
        Point::Affine(x, _) => (x % n) == sig.r,
    }
}

/// Result of a W=16 cycle-free Pollard rho solve.
#[derive(Clone, Debug)]
pub struct RhoResult {
    pub recovered: Option<u64>,
    pub verified: bool,
    pub ec_ops: u64,
    pub restarts: u32,
    pub mem_bytes: usize,
}

/// Cycle-free W=16 r-adding walk Pollard rho (Floyd cycle detection) with exact op accounting.
pub fn pollard_rho_w16(curve: &Curve, q_pt: Point, seed: u64) -> RhoResult {
    const W: usize = 16;
    let n = curve.order;
    let mut rng = SplitMix64::new(seed);
    let mut total_ops = 0u64;
    let mut restarts = 0u32;

    // Peak RAM: 16 precomputed (Point, u64, u64) step entries + 2 walk states = 18 * 32 B = 576 B.
    let mem_bytes = (W + 2) * 32;

    for attempt in 0..32u32 {
        if attempt > 0 {
            restarts += 1;
        }
        // Build W=16 r-adding walk table in O(W) group ops (doubling + addition chain)
        // so step scalars span exponentially wide residues while setup stays O(1).
        let mut step_pts = [Point::Inf; W];
        let mut step_a = [0u64; W];
        let mut step_b = [0u64; W];
        step_pts[0] = curve.g;
        step_a[0] = 1;
        step_b[0] = 0;
        step_pts[1] = q_pt;
        step_a[1] = 0;
        step_b[1] = 1;
        for i in 2..W {
            let dbl = curve.add(step_pts[i - 1], step_pts[i - 1]);
            let da = mod_add(step_a[i - 1], step_a[i - 1], n);
            let db = mod_add(step_b[i - 1], step_b[i - 1], n);
            let j = (rng.next_u64() as usize) % i;
            step_pts[i] = curve.add(dbl, step_pts[j]);
            step_a[i] = mod_add(da, step_a[j], n);
            step_b[i] = mod_add(db, step_b[j], n);
            total_ops += 2;
            if step_pts[i] == Point::Inf {
                step_pts[i] = curve.add(step_pts[i - 1], curve.g);
                step_a[i] = mod_add(step_a[i - 1], 1, n);
                step_b[i] = step_b[i - 1];
                total_ops += 1;
            }
        }

        // Start walk at a short linear combination of table entries (1 group addition).
        let s1 = (rng.next_u64() as usize) % W;
        let s2 = (rng.next_u64() as usize) % W;
        let start_pt = curve.add(step_pts[s1], step_pts[s2]);
        let start_a = mod_add(step_a[s1], step_a[s2], n);
        let start_b = mod_add(step_b[s1], step_b[s2], n);
        total_ops += 1;

        let step = |pt: Point, a: u64, b: u64, ops: &mut u64| -> (Point, u64, u64) {
            let idx = (Curve::x_coord(pt) as usize) & (W - 1);
            *ops += 1;
            (
                curve.add(pt, step_pts[idx]),
                mod_add(a, step_a[idx], n),
                mod_add(b, step_b[idx], n),
            )
        };

        let (mut tx, mut ta, mut tb) = (start_pt, start_a, start_b);
        let (mut hx, mut ha, mut hb) = (start_pt, start_a, start_b);
        let max_steps = (16.0 * (n as f64).sqrt()).ceil() as u64 + 256;

        for _ in 0..max_steps {
            (tx, ta, tb) = step(tx, ta, tb, &mut total_ops);
            (hx, ha, hb) = step(hx, ha, hb, &mut total_ops);
            (hx, ha, hb) = step(hx, ha, hb, &mut total_ops);
            if tx == hx {
                let db = mod_sub(tb, hb, n);
                if db != 0 {
                    let da = mod_sub(ha, ta, n);
                    if let Some(inv_db) = mod_inv(db, n) {
                        let cand = mod_mul(da, inv_db, n);
                        let (chk, vo) = curve.scalar_mul_counted(cand, curve.g);
                        total_ops += vo;
                        if chk == q_pt {
                            return RhoResult {
                                recovered: Some(cand),
                                verified: true,
                                ec_ops: total_ops,
                                restarts,
                                mem_bytes,
                            };
                        }
                    }
                }
                break;
            }
        }
    }

    RhoResult {
        recovered: None,
        verified: false,
        ec_ops: total_ops,
        restarts,
        mem_bytes,
    }
}
