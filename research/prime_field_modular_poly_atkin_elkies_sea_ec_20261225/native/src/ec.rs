//! Short Weierstrass elliptic curves E(F_p): y^2 = x^3 + a*x + b,
//! exact Shanks-Mestre BSGS point counting, curve sampling, and O(1)-RAM
//! W=16 negation-map cycle-free Brent Pollard rho solver.

use std::collections::HashMap;

use crate::field::{
    factor_u64, fp_add, fp_inv, fp_inv_c, fp_mul, fp_mul_c, fp_neg, fp_sqr, fp_sqr_c, fp_sub,
    gcd_u64, is_prime_u64, tonelli_shanks, OpCounter, SplitMix64,
};

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Point {
    Inf,
    Aff(u64, u64),
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Curve {
    pub p: u64,
    pub a: u64,
    pub b: u64,
    pub order: u64,
    pub trace: i64,
}

impl Curve {
    pub fn new_uncounted(p: u64, a: u64, b: u64) -> Option<Self> {
        let a = a % p;
        let b = b % p;
        // 4a^3 + 27b^2 != 0 mod p
        let a3 = fp_mul(fp_sqr(a, p), a, p);
        let b2 = fp_sqr(b, p);
        let disc = fp_add(fp_mul(4, a3, p), fp_mul(27, b2, p), p);
        if disc == 0 {
            return None;
        }
        Some(Self {
            p,
            a,
            b,
            order: 0,
            trace: 0,
        })
    }

    pub fn j_invariant(&self) -> u64 {
        let p = self.p;
        let a3 = fp_mul(fp_sqr(self.a, p), self.a, p);
        let b2 = fp_sqr(self.b, p);
        let num = fp_mul(1728 % p, fp_mul(4, a3, p), p);
        let den = fp_add(fp_mul(4, a3, p), fp_mul(27, b2, p), p);
        fp_mul(num, fp_inv(den, p).expect("nonsingular"), p)
    }

    pub fn frob_discriminant(&self) -> i128 {
        let t = self.trace as i128;
        t * t - 4 * (self.p as i128)
    }

    pub fn is_on_curve(&self, pt: Point) -> bool {
        match pt {
            Point::Inf => true,
            Point::Aff(x, y) => {
                if x >= self.p || y >= self.p {
                    return false;
                }
                let lhs = fp_sqr(y, self.p);
                let rhs = fp_add(
                    fp_add(fp_mul(fp_sqr(x, self.p), x, self.p), fp_mul(self.a, x, self.p), self.p),
                    self.b,
                    self.p,
                );
                lhs == rhs
            }
        }
    }

    #[inline]
    pub fn neg(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => Point::Aff(x, fp_neg(y, self.p)),
        }
    }

    #[inline]
    pub fn double(&self, pt: Point) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let p = self.p;
                let num = fp_add(fp_mul(3, fp_sqr(x, p), p), self.a, p);
                let den = fp_add(y, y, p);
                let lam = fp_mul(num, fp_inv(den, p).expect("y != 0"), p);
                let x3 = fp_sub(fp_sqr(lam, p), fp_add(x, x, p), p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(x, x3, p), p), y, p);
                Point::Aff(x3, y3)
            }
        }
    }

    #[inline]
    pub fn double_c(&self, pt: Point, c: &mut OpCounter) -> Point {
        match pt {
            Point::Inf => Point::Inf,
            Point::Aff(x, y) => {
                if y == 0 {
                    return Point::Inf;
                }
                let p = self.p;
                let x2 = fp_sqr_c(x, p, c);
                let num = fp_add(fp_add(x2, fp_add(x2, x2, p), p), self.a, p);
                let den = fp_add(y, y, p);
                let inv = fp_inv_c(den, p, c).expect("y != 0");
                let lam = fp_mul_c(num, inv, p, c);
                let lam2 = fp_sqr_c(lam, p, c);
                let x3 = fp_sub(lam2, fp_add(x, x, p), p);
                let y3 = fp_sub(fp_mul_c(lam, fp_sub(x, x3, p), p, c), y, p);
                Point::Aff(x3, y3)
            }
        }
    }

    #[inline]
    pub fn add(&self, p1: Point, p2: Point) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double(p1);
                    } else {
                        return Point::Inf;
                    }
                }
                let num = fp_sub(y2, y1, p);
                let den = fp_sub(x2, x1, p);
                let lam = fp_mul(num, fp_inv(den, p).expect("x1 != x2"), p);
                let x3 = fp_sub(fp_sub(fp_sqr(lam, p), x1, p), x2, p);
                let y3 = fp_sub(fp_mul(lam, fp_sub(x1, x3, p), p), y1, p);
                Point::Aff(x3, y3)
            }
        }
    }

    #[inline]
    pub fn add_c(&self, p1: Point, p2: Point, c: &mut OpCounter) -> Point {
        match (p1, p2) {
            (Point::Inf, q) | (q, Point::Inf) => q,
            (Point::Aff(x1, y1), Point::Aff(x2, y2)) => {
                let p = self.p;
                if x1 == x2 {
                    if y1 == y2 {
                        return self.double_c(p1, c);
                    } else {
                        return Point::Inf;
                    }
                }
                let num = fp_sub(y2, y1, p);
                let den = fp_sub(x2, x1, p);
                let inv = fp_inv_c(den, p, c).expect("x1 != x2");
                let lam = fp_mul_c(num, inv, p, c);
                let lam2 = fp_sqr_c(lam, p, c);
                let x3 = fp_sub(fp_sub(lam2, x1, p), x2, p);
                let y3 = fp_sub(fp_mul_c(lam, fp_sub(x1, x3, p), p, c), y1, p);
                Point::Aff(x3, y3)
            }
        }
    }

    pub fn mul_scalar(&self, mut k: u64, mut base: Point) -> Point {
        let mut acc = Point::Inf;
        while k > 0 {
            if (k & 1) == 1 {
                acc = self.add(acc, base);
            }
            k >>= 1;
            if k > 0 {
                base = self.double(base);
            }
        }
        acc
    }

    pub fn random_point(&self, rng: &mut SplitMix64) -> Point {
        let p = self.p;
        loop {
            let x = rng.gen_range(p);
            let rhs = fp_add(
                fp_add(fp_mul(fp_sqr(x, p), x, p), fp_mul(self.a, x, p), p),
                self.b,
                p,
            );
            if let Some(y) = tonelli_shanks(rhs, p) {
                let y = if (rng.next_u64() & 1) == 1 {
                    fp_neg(y, p)
                } else {
                    y
                };
                return Point::Aff(x, y);
            }
        }
    }

    pub fn point_order(&self, pt: Point, group_order_mult: u64) -> u64 {
        let mut ord = group_order_mult;
        for (q, _) in factor_u64(group_order_mult) {
            while ord.is_multiple_of(q) && self.mul_scalar(ord / q, pt) == Point::Inf {
                ord /= q;
            }
        }
        ord
    }
}

/// Exact point count #E(F_p) via Shanks-Mestre BSGS on E and its quadratic twist.
pub fn count_points_exact(p: u64, a: u64, b: u64) -> u64 {
    let e = Curve::new_uncounted(p, a, b).expect("nonsingular");
    // Find non-residue d for quadratic twist E^d: y^2 = x^3 + d^2 a x + d^3 b
    let mut d = 2u64;
    while crate::field::legendre_u64(d, p) != -1 {
        d += 1;
    }
    let d2 = fp_sqr(d, p);
    let d3 = fp_mul(d2, d, p);
    let et = Curve::new_uncounted(p, fp_mul(d2, a, p), fp_mul(d3, b, p)).expect("nonsingular twist");

    let bound = (2.0 * (p as f64).sqrt()).floor() as u64 + 1;
    let lo = (p + 1).saturating_sub(bound);
    let hi = p + 1 + bound;
    let width = hi - lo + 1;
    let m = (width as f64).sqrt().ceil() as u64 + 1;

    let mut rng = SplitMix64::new(p ^ a.rotate_left(17) ^ b.rotate_left(33) ^ 0x517cc1b727220a95);

    // Maintain candidate traces t in [-bound, bound]
    let mut lcm_e = 1u64;
    let mut lcm_t = 1u64;
    for iter in 0..40 {
        let use_twist = (iter & 1) == 1;
        let cur = if use_twist { &et } else { &e };
        let pt = cur.random_point(&mut rng);
        if pt == Point::Inf {
            continue;
        }
        // Baby steps: (-j)*pt -> j for j = 0..m
        let mut table: HashMap<Point, u64> = HashMap::with_capacity(m as usize + 1);
        let mut acc = Point::Inf;
        for j in 0..m {
            table.entry(cur.neg(acc)).or_insert(j);
            acc = cur.add(acc, pt);
        }
        let giant_step = acc; // +m*pt
        let mut gamma = cur.mul_scalar(lo, pt);
        let mut hits = Vec::new();
        for i in 0..=m {
            if let Some(&j) = table.get(&gamma) {
                let n_cand = lo + i * m + j;
                if n_cand >= lo && n_cand <= hi && cur.mul_scalar(n_cand, pt) == Point::Inf {
                    hits.push(n_cand);
                    break;
                }
            }
            gamma = cur.add(gamma, giant_step);
        }
        if let Some(&first_hit) = hits.first() {
            let ord = cur.point_order(pt, first_hit);
            if use_twist {
                lcm_t = lcm_u64(lcm_t, ord);
            } else {
                lcm_e = lcm_u64(lcm_e, ord);
            }
        }
        // Check if unique candidate N in [lo, hi] satisfies lcm_e | N and lcm_t | (2p+2 - N)
        let mut cands = Vec::new();
        let start = lo.div_ceil(lcm_e) * lcm_e;
        let mut cand = start;
        while cand <= hi {
            let twist_ord = 2 * p + 2 - cand;
            if twist_ord.is_multiple_of(lcm_t) {
                cands.push(cand);
                if cands.len() > 1 {
                    break;
                }
            }
            cand += lcm_e;
        }
        if cands.len() == 1 {
            return cands[0];
        }
    }
    // Fallback exact scan over x (only reachable for tiny degenerate curves)
    let mut cnt = 1u64;
    for x in 0..p {
        let rhs = fp_add(
            fp_add(fp_mul(fp_sqr(x, p), x, p), fp_mul(a, x, p), p),
            b,
            p,
        );
        if rhs == 0 {
            cnt += 1;
        } else if crate::field::legendre_u64(rhs, p) == 1 {
            cnt += 2;
        }
    }
    cnt
}

fn lcm_u64(a: u64, b: u64) -> u64 {
    let g = gcd_u64(a, b);
    ((a as u128 / g as u128) * (b as u128)).min(u64::MAX as u128) as u64
}

pub fn make_curve(p: u64, a: u64, b: u64) -> Option<Curve> {
    let mut c = Curve::new_uncounted(p, a, b)?;
    let n = count_points_exact(p, a, b);
    c.order = n;
    c.trace = (p as i64) + 1 - (n as i64);
    Some(c)
}

pub fn sample_prime_of_bits(bits: u32, rng: &mut SplitMix64, mod3_req: Option<u64>) -> u64 {
    let lo = 1u64 << (bits - 1);
    let mask = lo - 1;
    loop {
        let cand = lo | (rng.next_u64() & mask) | 1;
        if let Some(r) = mod3_req {
            if cand % 3 != r {
                continue;
            }
        }
        if cand > 11 && is_prime_u64(cand) {
            return cand;
        }
    }
}

/// Sample a prime-order ordinary curve with j not in {0, 1728}.
pub fn sample_prime_order_curve<F>(
    bits: u32,
    rng: &mut SplitMix64,
    mod3_req: Option<u64>,
    mut predicate: F,
) -> Curve
where
    F: FnMut(&Curve) -> bool,
{
    loop {
        let p = sample_prime_of_bits(bits, rng, mod3_req);
        for _ in 0..24 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if let Some(c) = make_curve(p, a, b) {
                if c.trace == 0 || c.order == p {
                    continue;
                }
                let j = c.j_invariant();
                if j == 0 || j == (1728 % p) {
                    continue;
                }
                if is_prime_u64(c.order) && c.order > 7 && predicate(&c) {
                    return c;
                }
            }
        }
    }
}

/// Sample an ordinary curve matching a general predicate (allows small cofactors).
pub fn sample_ordinary_curve<F>(
    bits: u32,
    rng: &mut SplitMix64,
    mod3_req: Option<u64>,
    mut predicate: F,
) -> Curve
where
    F: FnMut(&Curve) -> bool,
{
    loop {
        let p = sample_prime_of_bits(bits, rng, mod3_req);
        for _ in 0..24 {
            let a = 1 + rng.gen_range(p - 1);
            let b = 1 + rng.gen_range(p - 1);
            if let Some(c) = make_curve(p, a, b) {
                if c.trace == 0 || c.order == p {
                    continue;
                }
                let j = c.j_invariant();
                if j == 0 || j == (1728 % p) {
                    continue;
                }
                if predicate(&c) {
                    return c;
                }
            }
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct RhoResult {
    pub recovered_k: u64,
    pub verified: bool,
    pub steps: u64,
    pub ops30: u64,
    pub restarts: u64,
    pub wall_ms: f64,
}

/// O(1)-RAM cycle-free W=16 Brent Pollard rho solver with negation-collision detection
/// (`hare == +tort` or `hare == -tort`) and zero fruitless negation cycles.
pub fn pollard_rho_w16_neg(
    curve: &Curve,
    g: Point,
    q: Point,
    seed: u64,
) -> RhoResult {
    let t0 = std::time::Instant::now();
    let n = curve.order;
    let mut rng = SplitMix64::new(seed);
    let mut counter = OpCounter::default();
    let mut total_steps = 0u64;
    let mut restarts = 0u64;

    let step_limit = ((n as f64).sqrt() * 24.0).ceil() as u64 + 256;

    loop {
        let salt = rng.next_u64();
        let mut r_pts = [Point::Inf; 16];
        let mut r_u = [0u64; 16];
        let mut r_v = [0u64; 16];
        for j in 0..16 {
            let u = 1 + rng.gen_range(n - 1);
            let v = 1 + rng.gen_range(n - 1);
            let pu = curve.mul_scalar(u, g);
            let pv = curve.mul_scalar(v, q);
            r_pts[j] = curve.add(pu, pv);
            r_u[j] = u;
            r_v[j] = v;
        }

        // Pure cycle-free W=16 r-adding transition indexed by x-coordinate
        let step = |pt: Point, a: u64, b: u64, c: &mut OpCounter| -> (Point, u64, u64) {
            let idx = match pt {
                Point::Inf => 0usize,
                Point::Aff(x, _) => {
                    ((x ^ salt).wrapping_mul(0x9e37_79b9_7f4a_7c15) >> 60) as usize & 15
                }
            };
            let next_pt = curve.add_c(pt, r_pts[idx], c);
            let next_a = fp_add(a, r_u[idx], n);
            let next_b = fp_add(b, r_v[idx], n);
            (next_pt, next_a, next_b)
        };

        let a0 = 1 + rng.gen_range(n - 1);
        let b0 = 1 + rng.gen_range(n - 1);
        let p0 = curve.add(curve.mul_scalar(a0, g), curve.mul_scalar(b0, q));
        let (mut tort_p, mut tort_a, mut tort_b) = (p0, a0, b0);
        let (mut hare_p, mut hare_a, mut hare_b) = step(tort_p, tort_a, tort_b, &mut counter);
        total_steps += 1;

        let mut power = 1u64;
        let mut lam = 1u64;
        let mut local_steps = 1u64;
        let mut solved = None;

        while local_steps < step_limit {
            // Check both exact collision (hare == +tort) and negation collision (hare == -tort)
            let hit = match (tort_p, hare_p) {
                (Point::Inf, Point::Inf) => Some(1i8),
                (Point::Aff(tx, ty), Point::Aff(hx, hy)) if tx == hx => {
                    if ty == hy {
                        Some(1i8)
                    } else {
                        Some(-1i8)
                    }
                }
                _ => None,
            };
            if let Some(sign) = hit {
                let (da, db) = if sign == 1 {
                    (fp_sub(tort_a, hare_a, n), fp_sub(hare_b, tort_b, n))
                } else {
                    // tort + hare == O => (tort_a + hare_a)*G + (tort_b + hare_b)*Q == O
                    (
                        fp_add(tort_a, hare_a, n),
                        fp_neg(fp_add(tort_b, hare_b, n), n),
                    )
                };
                if db != 0 {
                    if let Some(inv_db) = fp_inv(db, n) {
                        let k_cand = fp_mul(da, inv_db, n);
                        if curve.mul_scalar(k_cand, g) == q {
                            solved = Some(k_cand);
                            break;
                        }
                    }
                }
                if sign == 1 {
                    break;
                }
            }
            if power == lam {
                tort_p = hare_p;
                tort_a = hare_a;
                tort_b = hare_b;
                power <<= 1;
                lam = 0;
            }
            let (np, na, nb) = step(hare_p, hare_a, hare_b, &mut counter);
            hare_p = np;
            hare_a = na;
            hare_b = nb;
            lam += 1;
            local_steps += 1;
            total_steps += 1;
        }

        if let Some(k) = solved {
            return RhoResult {
                recovered_k: k,
                verified: curve.mul_scalar(k, g) == q,
                steps: total_steps,
                ops30: counter.ops30(),
                restarts,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
            };
        }
        restarts += 1;
        if restarts > 64 {
            return RhoResult {
                recovered_k: 0,
                verified: false,
                steps: total_steps,
                ops30: counter.ops30(),
                restarts,
                wall_ms: t0.elapsed().as_secs_f64() * 1000.0,
            };
        }
    }
}
